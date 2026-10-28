# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Run a SciJava script in a Fiji assembled on the fly by jgo, with pinned dependencies.

Example:
    uv run run_fiji.py --dep ch.epfl.biop:bigdataviewer-biop-tools \
        --script my.groovy --param name=Nico --param count=3 --param input=F:/data/x.czi

Every coordinate without a version (and `--fiji latest`) is pinned to the latest
release found on the SciJava Maven repository; the resolved endpoint is printed so
the run can be reproduced exactly.

Only the process tree started here is ever killed (on timeout or Ctrl+C): other
JVMs running on the machine are never touched.

By default the Java preferences are kept in memory (see prefs/), so a run neither
reuses input values persisted by earlier runs nor alters the desktop Fiji's.
"""
import argparse
import locale
import os
import re
import signal
import subprocess
import sys
import threading
import urllib.request
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPOS = [
    "https://maven.scijava.org/content/groups/public",
    "https://repo1.maven.org/maven2",
]
MAIN_CLASS = "sc.fiji.Main"
# ImageJ 1.x patching and various Swing/AWT internals need these on Java 17+.
# The regular Fiji launcher passes them; jgo does not.
ADD_OPENS = [
    "--add-opens=java.base/java.lang=ALL-UNNAMED",
    "--add-opens=java.base/java.util=ALL-UNNAMED",
    "--add-opens=java.base/java.io=ALL-UNNAMED",
    "--add-opens=java.base/java.lang.reflect=ALL-UNNAMED",
    "--add-opens=java.desktop/sun.awt=ALL-UNNAMED",
    "--add-opens=java.desktop/javax.swing=ALL-UNNAMED",
    "--add-opens=java.desktop/java.awt=ALL-UNNAMED",
]


# "[ERROR]" lines SciJava prints at every startup, that do not mean the script failed.
BENIGN_ERRORS = [
    "Cannot create plugin: org.scijava.plugins.scripting.javascript.JavaScriptScriptLanguage",  # no Nashorn on Java 15+
]


def latest_release(group: str, artifact: str) -> str:
    path = f"{group.replace('.', '/')}/{artifact}/maven-metadata.xml"
    for repo in REPOS:
        try:
            with urllib.request.urlopen(f"{repo}/{path}", timeout=20) as r:
                xml = r.read().decode("utf-8")
        except Exception:
            continue
        m = re.search(r"<release>([^<]+)</release>", xml)
        if m:
            return m.group(1)
    sys.exit(f"Could not find a release of {group}:{artifact} in {REPOS}")


def pin(coord: str) -> str:
    """G:A -> G:A:<latest release>; G:A:V and G:A:V:classifier are kept as given."""
    parts = coord.split(":")
    if len(parts) < 2:
        sys.exit(f"Invalid coordinate (expected groupId:artifactId[:version]): {coord}")
    if len(parts) == 2 or parts[2] in ("", "latest", "RELEASE"):
        parts = parts[:2] + [latest_release(parts[0], parts[1])] + parts[3:]
    return ":".join(parts)


def scijava_literal(value: str) -> str:
    """Quote a value for SciJava's `--run script "k=v,..."` parser (Parsington).

    Always a double-quoted string literal: the target type (int, double, boolean,
    File...) is converted by SciJava. Backslashes and double quotes are escaped;
    single quotes and commas are fine inside double quotes.
    """
    return '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'


def param_string(params: list[str]) -> str:
    items = []
    for p in params:
        if "=" not in p:
            sys.exit(f"--param must be key=value, got: {p}")
        k, v = p.split("=", 1)
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", k):
            sys.exit(f"Invalid parameter name: {k}")
        items.append(f"{k}={scijava_literal(v)}")
    return ",".join(items)


SCRIPT_PARAM = re.compile(
    r"^\s*#@\s*(?:(output|input|both)\b)?\s*"   # optional io type
    r"([A-Za-z_][\w.$]*(?:\[\])?)\s*"            # type, e.g. String, File[], org.scijava.log.LogService
    r"(?:\(.*\))?\s*"                            # optional (attributes)
    r"([A-Za-z_]\w*)\s*$"                        # name
)


def script_inputs(script: Path) -> list[tuple[str, str]]:
    """(type, name) of the `#@` inputs a value must be given for (services are injected)."""
    inputs = []
    for line in script.read_text(encoding="utf-8", errors="replace").splitlines():
        m = SCRIPT_PARAM.match(line)
        if not m:
            continue
        io, typ, name = m.groups()
        if io == "output":
            continue
        simple = typ.rsplit(".", 1)[-1]
        if simple.endswith("Service") or simple == "Context":
            continue
        inputs.append((typ, name))
    return inputs


def kill_tree(proc: subprocess.Popen) -> None:
    """Kill the process we started and its children (jgo -> java), nothing else."""
    if proc.poll() is not None:
        return
    if os.name == "nt":
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fiji", default="latest", help="sc.fiji:fiji version (default: latest release)")
    ap.add_argument("--dep", action="append", default=[], help="extra Maven coordinate G:A[:V] (repeatable)")
    ap.add_argument("--script", required=True, help="SciJava script to run (.groovy, .py, .ijm, ...)")
    ap.add_argument("--param", action="append", default=[], help="script input key=value (repeatable)")
    ap.add_argument("--heap", default="4G", help="max heap (default 4G)")
    ap.add_argument("--java-version", default=None, help="force a Java version (e.g. 21); default: jgo decides")
    ap.add_argument("--jvm-arg", action="append", default=[], help="extra JVM argument (repeatable)")
    ap.add_argument("--gui", action="store_true", help="do not run headless (needed for dialogs, BDV windows)")
    ap.add_argument("--timeout", type=float, default=None, help="kill the run (only this process tree) after N seconds")
    ap.add_argument("--verbose-log", action="store_true", help="keep SLF4J/logback DEBUG output")
    ap.add_argument("--persist-prefs", action="store_true",
                    help="use the real Java preferences (shared with the desktop Fiji) instead of in-memory ones")
    ap.add_argument("--allow-missing", action="store_true",
                    help="run even if some script inputs are not given (SciJava then cancels or uses stale values)")
    ap.add_argument("--update", action="store_true", help="rebuild the cached jgo environment (SNAPSHOTs)")
    ap.add_argument("--dry-run", action="store_true", help="print the java command line, do not run")
    args = ap.parse_args()

    script = Path(args.script).resolve()
    if not script.is_file():
        sys.exit(f"Script not found: {script}")

    # Headless SciJava does not fail on a missing input: it silently cancels (exit code 0),
    # or reuses the value persisted by a previous run. Catch that before starting a JVM.
    given = {p.split("=", 1)[0] for p in args.param}
    declared = script_inputs(script)
    missing = [f"{t} {n}" for t, n in declared if n not in given]
    unknown = sorted(given - {n for _, n in declared})
    if unknown:
        print(f"[run_fiji] WARNING: not declared as #@ inputs in the script: {', '.join(unknown)}", file=sys.stderr)
    if missing and not args.allow_missing:
        sys.exit("[run_fiji] missing script inputs (pass them with --param, or use --allow-missing): "
                 + ", ".join(missing))

    coords = [pin(f"sc.fiji:fiji:{args.fiji}")] + [pin(c) for c in args.dep]
    endpoint = "+".join(coords) + "@" + MAIN_CLASS
    print(f"[run_fiji] endpoint: {endpoint}", file=sys.stderr, flush=True)

    jvm = list(ADD_OPENS) + ["-Dstdout.encoding=UTF-8", "-Dstderr.encoding=UTF-8"]
    if not args.gui:
        jvm.append("-Djava.awt.headless=true")
    if not args.verbose_log:
        jvm.append(f"-Dlogback.configurationFile={SKILL_DIR / 'logback-quiet.xml'}")
    if not args.persist_prefs:
        jvm.append("-Djava.util.prefs.PreferencesFactory=fijijgo.InMemoryPreferences")
    jvm += args.jvm_arg

    prog = [] if args.gui else ["--headless"]
    prog += ["--run", str(script)]
    if args.param:
        prog.append(param_string(args.param))
    if not args.gui:
        # SciJava runs the --run operations in order: this one ends the JVM once the script is
        # done, even if it left non-daemon threads (ImageJ 1.54's ThreadUtil pool otherwise
        # keeps a headless JVM alive forever after any ImageJ filter).
        prog += ["--run", str(SKILL_DIR / "exit.groovy")]

    cmd = ["jgo", "--color", "plain", "--resolver", "mvn", "--class-path-only", "--max-heap", args.heap]
    if args.java_version:
        cmd += ["--java-version", args.java_version]
    if args.update:
        cmd.append("--update")
    if args.dry_run:
        cmd.append("--dry-run")
    # jgo syntax: JVM args directly after the endpoint, then a single `--`, then program args.
    cmd.append("run")
    if not args.persist_prefs:
        cmd += ["--add-classpath", str(SKILL_DIR / "prefs" / "lib")]
    cmd += [endpoint, *jvm, "--", *prog]

    popen_kw = {}
    if os.name == "nt":
        popen_kw["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
    else:
        popen_kw["start_new_session"] = True
    # Output is relayed line by line and scanned: SciJava reports a failing script with
    # "[ERROR] ..." lines but still exits with code 0.
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, **popen_kw)
    print(f"[run_fiji] started jgo, pid {proc.pid}", file=sys.stderr, flush=True)
    errors = []

    def relay():
        for raw in proc.stdout:
            # Java writes UTF-8 or the platform code page depending on the stream: try both
            try:
                line = raw.decode("utf-8")
            except UnicodeDecodeError:
                line = raw.decode(locale.getpreferredencoding(False), errors="replace")
            sys.stdout.write(line)
            sys.stdout.flush()
            if line.startswith("[ERROR]") and not any(b in line for b in BENIGN_ERRORS):
                errors.append(line.rstrip())

    relay_thread = threading.Thread(target=relay, daemon=True)
    relay_thread.start()
    try:
        code = proc.wait(timeout=args.timeout)
        relay_thread.join(timeout=10)
        if code == 0 and errors:
            print(f"[run_fiji] the JVM exited with 0 but SciJava reported {len(errors)} error(s), "
                  f"first: {errors[0][:200]}", file=sys.stderr)
            return 3
        return code
    except subprocess.TimeoutExpired:
        print(f"[run_fiji] timeout after {args.timeout}s, killing pid {proc.pid} and its children", file=sys.stderr)
        kill_tree(proc)
        return 124
    except KeyboardInterrupt:
        kill_tree(proc)
        return 130


if __name__ == "__main__":
    sys.exit(main())
