"""psfdistill: from a bead acquisition to the distilled PSF of every channel, its fit and pictures.

Standalone (the default):
    uv run psfdistill run FOLDER...       process each session folder: raw/ + session.yaml
    uv run psfdistill figures FOLDER...   redraw cross-sections.png from the saved PSFs

Facility mode (psfdistill.toml with a [facility] table):
    uv run psfdistill               import the inbox, process every session not done yet, rebuild psf.csv
    uv run psfdistill run NAME...   (re)process the named sessions; a trial: run _extra/NAME
    uv run psfdistill table         rebuild psf.csv and the viewer only
    uv run psfdistill figures [NAME...]  redraw cross-sections.png from the saved PSFs
    uv run psfdistill status        list the sessions and what they have
    uv run psfdistill import        copy the inbox into the library, process nothing
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import config, pipeline
from .session import Session, sessions

FACILITY_ONLY = {"all", "table", "status", "import"}


def pending(s: Session) -> bool:
    stamp = s.work / "done"
    if not any(s.folder.glob("psf_*.json")) or not stamp.exists():
        return True
    return s.input_mtime() > stamp.stat().st_mtime


def session_of(arg: str) -> Session:
    """A facility session by name (`_extra/NAME` for a trial), else any folder by its path."""
    if config.FACILITY and (config.PSF_ROOT / arg).is_dir():
        return Session(config.PSF_ROOT / arg)
    folder = Path(arg)
    if not folder.is_dir():
        sys.exit(f"psfdistill: no session folder {arg}"
                 + (f" (neither a path nor a name under {config.PSF_ROOT})" if config.FACILITY else ""))
    if not (folder / "raw").is_dir():
        sys.exit(f"psfdistill: {arg} has no raw/: put the acquisition in {folder / 'raw'}")
    return Session(folder.resolve())


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="psfdistill", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="all", choices=["all", "run", "table", "status", "import", "figures"])
    ap.add_argument("names", nargs="*", help="session folders (standalone) or names (facility)")
    ap.add_argument("--force", action="store_true", help="re-export the acquisition even if cached")
    a = ap.parse_args(argv)

    if a.command in FACILITY_ONLY and not config.FACILITY:
        ap.print_help()
        sys.exit(f"\npsfdistill: `{a.command}` needs the facility mode ({config.CONFIG_FILE} with a "
                 "[facility] table); standalone, run `psfdistill run FOLDER`")

    if a.command == "status":
        for s in sessions():
            files = sorted(f.name for f in s.folder.iterdir() if f.is_file())
            print(f"{s.name}\n   {'PENDING' if pending(s) else 'done'}; {', '.join(files) or 'raw only'}"
                  + (f"\n   ! {'; '.join(s.check())}" if s.check() else ""))
        return
    if a.command == "import":
        pipeline.import_inbox()
        return
    if a.command == "figures":
        if not a.names and not config.FACILITY:
            sys.exit("psfdistill: figures FOLDER...")
        for s in ([session_of(n) for n in a.names] or sessions()):
            if any(s.folder.glob("psf_*.json")):
                pipeline.draw_cross_sections(s)
        return

    failed = []
    if a.command == "run":
        if not a.names:
            sys.exit("psfdistill: run FOLDER..." + (" or NAME..." if config.FACILITY else ""))
        todo = [session_of(n) for n in a.names]
    elif a.command == "all":
        pipeline.import_inbox()
        todo = [s for s in sessions() if pending(s)]
    else:
        todo = []
    for s in todo:
        try:
            pipeline.run(s, force=a.force)
        except Exception as e:
            # a RuntimeError says what to do (fill in session.yaml...); anything else is a bug, whose
            # traceback a run by name shows, and the unattended run of every session logs and passes
            if a.command == "run" and not isinstance(e, RuntimeError):
                raise
            failed.append(s.name)
            pipeline.log(f"{s.name}: STOPPED: {e}")
    if failed:
        pipeline.log("stopped: " + ", ".join(failed))
    # psf.csv and the viewer list the facility's sessions: rebuilt when one of them may have changed
    if a.command in ("all", "table") or any(s.facility for s in todo):
        pipeline.table()
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
