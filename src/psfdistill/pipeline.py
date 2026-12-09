"""From a bead acquisition to the session's PSFs, fits and pictures, and, in the facility mode, from
all sessions to psf.csv and the viewer.

Steps of one session (intermediates in Session.work, results in the session folder):

1. export   Fiji (Bio-Formats) writes the acquisition as a TIFF hyperstack, with its metadata.
2. select   Python detects the beads, measures them in every channel and keeps the single ones.
3. average  Fiji runs bigdataviewer-biop-tools' AveragePSFFromSpotsCommand on the kept beads.
4. write    psf_<channel>.tif / .json, cross-sections.png, beads.png, beads.xml.
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import date
from pathlib import Path

import numpy as np
import tifffile
import yaml

from . import __version__, beads as B, config, figures
from .fit import expected_fwhm_nm, fit_psf, theory_fwhm_nm
from .session import Session, draft_yaml, sessions, tag_key, tag_nm, valid_tag

RAW_SKIP = {".xml", ".yaml", ".yml", ".md", ".txt", ".json", ".csv", ".png", ".url", ".lnk"}

CSV_COLUMNS = ["session", "date", "scope", "objective", "path", "channel", "collar", "reference_channel",
               "excitation_nm", "emission", "beads", "bead_nm",
               "voxel_x_nm", "voxel_y_nm", "voxel_z_nm", "raw_voxel_x_nm", "raw_voxel_y_nm", "raw_voxel_z_nm",
               "fwhm_x_nm", "fwhm_y_nm", "fwhm_z_nm", "r2_x", "r2_y", "r2_z",
               "theory_fwhm_x_nm", "theory_fwhm_y_nm", "theory_fwhm_z_nm",
               "expected_fwhm_x_nm", "expected_fwhm_y_nm", "expected_fwhm_z_nm",
               "centre_x_nm", "centre_y_nm", "centre_z_nm", "shift_x_nm", "shift_y_nm", "shift_z_nm",
               "method", "version"]


def log(msg: str) -> None:
    print(f"[psfdistill] {msg}", flush=True)


def write_if_changed(path: Path, data: bytes) -> bool:
    """The library is OneDrive-synced: an unchanged file must not be rewritten (it would upload)."""
    if path.exists() and path.read_bytes() == data:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    log(f"wrote {path}")
    return True


def git_version() -> str:
    try:
        rev = subprocess.run(["git", "-C", str(config.REPO), "describe", "--always", "--dirty"],
                             capture_output=True, text=True, check=True).stdout.strip()
        return f"psfdistill {__version__} ({rev})"
    except Exception:
        return f"psfdistill {__version__}"


def run_fiji(script: str, params: dict, timeout: int = 3600) -> str:
    cmd = ["uv", "run", str(config.FIJI_LAUNCHER), "--fiji", config.FIJI_VERSION, "--heap", config.FIJI_HEAP,
           "--timeout", str(timeout), "--script", str(config.REPO / "fiji" / script)]
    for d in config.FIJI_DEPS:
        cmd += ["--dep", d]
    for k, v in params.items():
        cmd += ["--param", f"{k}={v}"]
    log(f"Fiji: {script}")
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    out = proc.stdout + proc.stderr
    for line in out.splitlines():
        if line.startswith(("[Average PSF]", "[run_fiji] endpoint", "TrackMate file", "Sources:")):
            log("  " + line)
    if proc.returncode != 0:
        sys.stderr.write(out[-4000:])
        raise RuntimeError(f"Fiji script {script} failed (exit {proc.returncode})")
    return out


# --- 1. export --------------------------------------------------------------------------------

@dataclass
class Acquisition:
    """One raw file and series of a session. A session may hold several, when its channels could not
    all be taken in one (two dichroics, say): each then repeats the reference channel under its raw
    name `reference`, and its channels' shifts are measured against that copy."""
    index: int
    file: Path
    series: int
    reference: str | None = None        # raw channel name; the first acquisition uses reference_channel

    def work(self, s: Session) -> Path:
        return s.work if self.index == 0 else s.work / f"acquisition-{self.index + 1}"

    def suffix(self) -> str:
        """For the per-acquisition files of the session folder: beads.png, beads_2.png..."""
        return "" if self.index == 0 else f"_{self.index + 1}"


def acquisitions(s: Session) -> list[Acquisition]:
    y = s.yaml()
    if y.get("acquisitions"):
        return [Acquisition(k, s.raw / a["file"], int(a.get("series", 0)), a.get("reference"))
                for k, a in enumerate(y["acquisitions"])]
    acq = y.get("acquisition") or {}
    if acq.get("file"):
        return [Acquisition(0, s.raw / acq["file"], int(acq.get("series", 0)))]
    files = [f for f in s.raw.iterdir() if f.is_file() and f.suffix.lower() not in RAW_SKIP]
    if len(files) != 1:
        raise RuntimeError(f"{s.name}: {len(files)} candidate acquisitions in raw/ "
                           f"({', '.join(f.name for f in files)}); name one in session.yaml, "
                           f"acquisition: {{file: ..., series: ...}}, or several under acquisitions:")
    return [Acquisition(0, files[0], 0)]


def z_step_um(s: Session) -> float | None:
    """The z spacing session.yaml gives, for a raw file that does not (`z_step_um`); None otherwise."""
    z = s.yaml().get("z_step_um")
    return float(z) if isinstance(z, (int, float)) and z > 0 else None


def export(s: Session, a: Acquisition, force: bool = False) -> dict:
    work = a.work(s)
    work.mkdir(parents=True, exist_ok=True)
    tif, meta_file = work / "stack.tif", work / "stack.json"
    z = z_step_um(s)
    old = json.loads(meta_file.read_text()) if meta_file.exists() else None
    if force or not tif.exists() or old is None or old["file"] != str(a.file) or old["series"] != a.series \
            or old.get("z_step_um") != z or a.file.stat().st_mtime > tif.stat().st_mtime:
        out = run_fiji("export_stack.groovy", {"input": a.file.as_posix(), "series": a.series,
                                               "output": tif.as_posix(), "z_step_um": z or 0})
        line = next(l for l in out.splitlines() if "metadata = " in l)
        meta_file.write_text(line.split("metadata = ", 1)[1], encoding="utf-8")
    meta = json.loads(meta_file.read_text(encoding="utf-8"))
    yaml_file = s.folder / "session.yaml"
    if not yaml_file.exists():
        write_if_changed(yaml_file, draft_yaml(s, meta, a.file.name, a.series).encode("utf-8"))
        if not s.facility:
            # the microscope is described there, and the draft only guesses: a person checks it first
            raise RuntimeError(f"{s.name}: drafted {yaml_file} from the metadata; check it, fill in what "
                               "it leaves empty (na, immersion, modality, beads), and run again")
    if meta["voxel_um"][2] is None:
        raise RuntimeError(f"{s.name}: {a.file.name} gives no z spacing; set z_step_um (µm) in session.yaml")
    return meta


def channel_map(s: Session, meta: dict, a: Acquisition) -> list[tuple[str, int]]:
    """(tag, index in the stack) per channel of this acquisition, in tag order, from session.yaml.
    A channel belongs to the acquisition its entry names (`acquisition: 2`), the first by default."""
    names = [c["name"] for c in meta["channels"]]
    chans = s.yaml().get("channels") or {}
    out = []
    for tag, entry in chans.items():
        if not valid_tag(tag):
            raise RuntimeError(f"{s.name}: session.yaml channel {tag!r}: a channel's key is its excitation "
                               "line in nm, e.g. '488' (or '577-647' when two channels share a line)")
        entry = entry or {}
        if int(entry.get("acquisition", 1)) - 1 != a.index:
            continue
        name = entry.get("name")
        if name is None:
            raise RuntimeError(f"{s.name}: session.yaml channel {tag} has no `name` (the raw channel name)")
        out.append((str(tag), names.index(name)))
    return sorted(out, key=lambda t: tag_key(t[0]))


# --- 2. select --------------------------------------------------------------------------------

def select(s: Session, a: Acquisition, meta: dict, stack: np.ndarray, ref_index: int,
           p: B.Params) -> tuple[list[B.Bead], dict]:
    vox = meta["voxel_um"]
    repaired = B.repair_bad_planes(stack)
    if repaired:
        log(f"replaced glitched planes (z, channel): {repaired}")
    peaks = B.detect(stack[:, ref_index], vox, p)
    # Only the central field is measured, and around it whatever could crowd a bead inside it
    shape = stack.shape[2:]
    reach = B.field_radius_um(shape, vox, p) + p.isolation_um + p.xy_margin_um
    near = np.array([B.off_axis_um(pk, shape, vox) <= reach for pk in peaks], dtype=bool)
    log(f"{len(peaks)} detections, {int(near.sum())} in or near the central field; fitting them in every channel")
    peaks = peaks[near]
    beads = B.measure(stack, peaks, vox, ref_index, p)
    population = B.select(stack, beads, vox, ref_index, p)
    population["repaired_planes_zc"] = repaired
    population["detections_whole_field"] = len(near)
    kept = [b for b in beads if b.single]
    log(f"{len(kept)} single beads kept out of {sum('missing-channel' not in b.reasons for b in beads)}")
    with open(a.work(s) / "spots.csv", "w", newline="") as f:
        f.write("x_um,y_um,z_um,visible,quality\n")
        for b in beads:
            z, y, x = b.zyx_px
            f.write(f"{x * vox[0]:.5f},{y * vox[1]:.5f},{z * vox[2]:.5f},{int(b.single)},{b.amplitude:.1f}\n")
    return beads, population


def _xz_crop(stack, b, ref_index, hxy, hz):
    z, y, x = np.round(b.zyx_px).astype(int)
    return stack[max(z - hz, 0):z + hz + 1, ref_index, y, max(x - hxy, 0):x + hxy + 1].astype(float)


def selection_figure(s: Session, stack, beads, ref_index, meta, p: B.Params) -> bytes:
    vox = meta["voxel_um"]
    hxy, hz = int(round(2.0 / vox[0])), int(round(4.0 / vox[2]))
    rng = np.random.default_rng(0)
    kept = [b for b in beads if b.single]
    rejected = [b for b in beads if "missing-channel" not in b.reasons and not b.single
                and not {"border", "z-edge", "off-centre", "surplus"} & set(b.reasons)]
    pick = lambda lst: [lst[i] for i in sorted(rng.choice(len(lst), min(12, len(lst)), replace=False))] if lst else []
    ck = [(_xz_crop(stack, b, ref_index, hxy, hz), f"x{b.relative_brightness:.2f}") for b in pick(kept)]
    cr = [(_xz_crop(stack, b, ref_index, hxy, hz), f"{','.join(b.reasons)[:22]}") for b in pick(rejected)]
    mip = stack[:, ref_index].max(0).astype(float)
    ny, nx = mip.shape
    field = ((ny - 1) / 2, (nx - 1) / 2, B.field_radius_um((ny, nx), vox, p) / vox[0])
    return figures.selection(mip, beads, ck, cr, f"{s.name}: bead selection (reference channel)", vox[2] / vox[0],
                             field)


# --- 3 + 4. average, fit, write --------------------------------------------------------------

def draw_cross_sections(s: Session) -> None:
    """cross-sections.png from the session's psf_<tag>.tif and .json, in channel order."""
    tags = sorted((f.stem.split("_")[1] for f in s.folder.glob("psf_*.json")), key=tag_key)
    docs = {t: json.loads((s.folder / f"psf_{t}.json").read_text(encoding="utf-8")) for t in tags}
    psfs = [(t, tifffile.imread(s.folder / f"psf_{t}.tif")) for t in tags]
    first = docs[tags[0]]
    counts = " / ".join(str(n) for n in dict.fromkeys(docs[t]["beads"] for t in tags))     # one per acquisition
    title = f"{s.scope}  {s.objective}  {s.path}  {s.date}  ({counts} beads)"
    png = figures.cross_sections(psfs, first["voxel_nm"], [docs[t]["fwhm_nm"] for t in tags], title)
    write_if_changed(s.folder / "cross-sections.png", png)


def run(s: Session, force: bool = False, p: B.Params | None = None) -> None:
    started = time.time()
    # session.yaml `selection:` overrides the bead-selection thresholds for that session, e.g.
    # `detection_snr: 40` where a crowd of faint specks would otherwise outnumber the beads
    overrides = s.yaml().get("selection") or {}
    unknown = set(overrides) - set(vars(B.Params()))
    if unknown:
        raise RuntimeError(f"{s.name}: session.yaml selection: no parameter {', '.join(sorted(unknown))}")
    p = p or B.Params(**{k: tuple(v) if isinstance(v, list) else v for k, v in overrides.items()})
    if overrides:
        log(f"{s.name}: selection overrides {overrides}")
    problems = s.check()
    if problems:
        log(f"{s.name}: " + "; ".join(problems))
    ref_tag, ref_fwhm = None, None
    for a in acquisitions(s):
        ref_tag, ref_fwhm = run_acquisition(s, a, ref_tag, ref_fwhm, force, p)
    draw_cross_sections(s)
    # outputs are only rewritten when they change, so their mtimes cannot tell what is up to date: a stamp in work/ does
    stamp = s.work / "done"
    stamp.touch()
    os.utime(stamp, (started, started))


def run_acquisition(s: Session, a: Acquisition, ref_tag: str | None, ref_fwhm, force: bool,
                    p: B.Params) -> tuple[str, list]:
    """Select, average and fit the channels of one acquisition; shifts are against its own copy of the
    reference channel. Returns the reference tag and, from the first acquisition, its FWHM."""
    meta = export(s, a, force)
    y = s.yaml()
    chans = channel_map(s, meta, a)
    names = [c["name"] for c in meta["channels"]]
    if a.index == 0:
        ref_tag = str(y.get("reference_channel") or chans[0][0])
        ref_index = dict(chans)[ref_tag]
    elif a.reference in names:
        ref_index = names.index(a.reference)
    else:
        raise RuntimeError(f"{s.name}: acquisition {a.index + 1} needs `reference`, its raw name for channel "
                           f"{ref_tag} (one of {names})")
    log(f"{s.name}, {a.file.name}: channels {chans}, reference {ref_tag} ({names[ref_index]})")

    work = a.work(s)
    stack = tifffile.imread(work / "stack.tif")
    if stack.ndim == 3:
        stack = stack[:, None]
    # Only the channels measured: one left out (binned, say) must not reject the beads of the others
    used = sorted({idx for _, idx in chans} | {ref_index})
    stack = stack[:, used]
    beads, population = select(s, a, meta, stack, used.index(ref_index), p)
    write_if_changed(s.folder / f"beads{a.suffix()}.png",
                     selection_figure(s, stack, beads, used.index(ref_index), meta, p))
    del stack

    fiji_out = work / "fiji"
    if fiji_out.exists():
        shutil.rmtree(fiji_out)
    # With a z spacing from session.yaml, the beads are averaged from the exported stack, which carries
    # it: the raw file would be opened without one.
    source, series = (work / "stack.tif", 0) if z_step_um(s) else (a.file, a.series)
    run_fiji("average_psf.groovy", {
        "input": source.as_posix(), "series": series, "spots_csv": (work / "spots.csv").as_posix(),
        "trackmate_file": (work / "beads.xml").as_posix(), "output_dir": fiji_out.as_posix(),
        "psf_size_x": 128, "psf_size_y": 128, "psf_size_z": 128,
        "voxel_size_x": 0, "voxel_size_y": 0, "voxel_size_z": 0, "n_threads": 8})
    write_if_changed(s.folder / f"beads{a.suffix()}.xml", (work / "beads.xml").read_bytes())

    raw_voxel_nm = [v * 1000 for v in meta["voxel_um"]]
    n_beads = sum(b.single for b in beads)
    rejections = {}
    for b in beads:
        if "missing-channel" not in b.reasons:
            for r in b.reasons:
                rejections[r] = rejections.get(r, 0) + 1

    def fit_channel(idx):
        f = fiji_out / f"psf_c{idx}.tif"
        with tifffile.TiffFile(f) as t:
            psf = t.asarray()
            ij = t.imagej_metadata or {}
            xres = t.pages[0].tags["XResolution"].value
        voxel_nm = [1000 * xres[1] / xres[0], 1000 * xres[1] / xres[0], 1000 * float(ij.get("spacing", meta["voxel_um"][2]))]
        return fit_psf(psf, voxel_nm), voxel_nm, f

    fits = {}
    for tag, idx in chans:
        fit, voxel_nm, f = fit_channel(idx)
        fits[tag] = (fit, voxel_nm)
        write_if_changed(s.folder / f"psf_{tag}.tif", f.read_bytes())
    ref_fit = fits[ref_tag][0] if a.index == 0 else fit_channel(ref_index)[0]
    ref_centre = np.array(ref_fit["centre_nm"])
    if a.index == 0:
        ref_fwhm = ref_fit["fwhm_nm"]
    else:
        log(f"reference {ref_tag}, FWHM here {[round(v) for v in ref_fit['fwhm_nm']]} nm, "
            f"in the first acquisition {[round(v) for v in ref_fwhm]} nm")

    channels_yaml = y.get("channels") or {}
    bead_nm = y.get("bead_nm")
    bead_nm = float(bead_nm) if isinstance(bead_nm, (int, float)) else None
    for tag, idx in chans:
        fit, voxel_nm = fits[tag]
        entry = channels_yaml.get(tag) or {}
        em = entry.get("emission_nm") or meta["channels"][idx].get("emission_nm")
        if not em and entry.get("emission"):
            # a filter written as centre/width, e.g. "ET525/50m": its centre
            m = re.search(r"(\d{3})/\d+", str(entry["emission"]))
            em = int(m.group(1)) if m else None
        theory = theory_fwhm_nm(s.na, em, s.immersion, s.modality) if em and s.immersion and s.na else None
        doc = {
            "voxel_nm": voxel_nm,
            "raw_voxel_nm": raw_voxel_nm,
            "fwhm_nm": fit["fwhm_nm"],
            "r2": fit["r2"],
            "theory_fwhm_nm": theory,
            "bead_nm": bead_nm,
            "expected_fwhm_nm": [round(v, 1) for v in expected_fwhm_nm(theory, bead_nm, raw_voxel_nm[:2])]
            if theory and bead_nm is not None else None,
            "centre_nm": fit["centre_nm"],
            "shift_nm": (np.array(fit["centre_nm"]) - ref_centre).tolist(),
            "beads": n_beads,
            "method": ("median of the single beads, re-centred on their reference-channel position "
                       "(bigdataviewer-biop-tools AveragePSFFromSpotsCommand, " + config.FIJI_DEPS[0].split(":")[-1] +
                       "); 1D Gaussian + offset along x, y, z, window 1.5 x FWHM"),
            "version": git_version(),
            "channel_name": meta["channels"][idx]["name"],
            "emission_nm_for_theory": em,
            "fit_profiles": fit["profiles"],
            "selection": {"detections": len(beads), "beads_seen_in_every_channel":
                          sum("missing-channel" not in b.reasons for b in beads),
                          "rejections": rejections, "params": {k: v for k, v in vars(p).items()},
                          "population": population},
            "acquisition": {"file": a.file.name, "series": a.series},
        }
        if a.index > 0:
            # the shift is against this acquisition's copy of the reference; how alike the two copies are
            doc["reference_copy"] = {"name": names[ref_index], "fwhm_nm": ref_fit["fwhm_nm"],
                                     "fwhm_nm_first_acquisition": ref_fwhm}
        write_if_changed(s.folder / f"psf_{tag}.json", (json.dumps(doc, indent=1) + "\n").encode("utf-8"))
        expected = doc["expected_fwhm_nm"]
        log(f"{tag}: FWHM x/y/z {'/'.join(f'{v:.0f}' for v in fit['fwhm_nm'])} nm"
            + (f", expected {'/'.join(f'{v:.0f}' for v in expected)}" if expected else "")
            + f", {n_beads} beads")
    return ref_tag, ref_fwhm


# --- psf.csv ---------------------------------------------------------------------------------

def table() -> None:
    rows = []
    for s in sessions():
        y = s.yaml()
        for js in sorted(s.folder.glob("psf_*.json"), key=lambda f: tag_key(f.stem.split("_")[1])):
            tag = js.stem.split("_")[1]
            d = json.loads(js.read_text(encoding="utf-8"))
            ch = (y.get("channels") or {}).get(tag) or {}
            row = {"session": s.name, "date": s.date, "scope": s.scope, "objective": s.objective, "path": s.path,
                   "channel": tag, "collar": y.get("collar", ""), "reference_channel": y.get("reference_channel", ""),
                   "excitation_nm": tag_nm(tag), "emission": ch.get("emission", ""), "beads": d["beads"],
                   "bead_nm": "" if d.get("bead_nm") is None else f"{d['bead_nm']:g}",
                   "method": d["method"], "version": d["version"]}
            for key, col in (("voxel_nm", "voxel"), ("raw_voxel_nm", "raw_voxel"), ("fwhm_nm", "fwhm"),
                             ("r2", "r2"), ("theory_fwhm_nm", "theory_fwhm"), ("expected_fwhm_nm", "expected_fwhm"),
                             ("centre_nm", "centre"), ("shift_nm", "shift")):
                vals = d.get(key) or ["", "", ""]
                for axis, v in zip("xyz", vals):
                    name = f"{col}_{axis}" if col == "r2" else f"{col}_{axis}_nm"
                    row[name] = "" if v == "" else (f"{v:.4f}" if col == "r2" else f"{v:.1f}")
            rows.append(row)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=CSV_COLUMNS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    write_if_changed(config.PSF_ROOT / "psf.csv", buf.getvalue().encode("utf-8"))
    log(f"psf.csv: {len(rows)} rows")
    from . import viewer
    write_viewer(viewer.build())


def newest_input(root: Path) -> str:
    """The newest file under data/psf, UTC to the second, for the manifest's `inputs_seen`: the
    site's publish warns when a newer file appears there (docs/library.md in the site repo)."""
    from datetime import datetime, timezone
    skip = {"Thumbs.db", "desktop.ini"}
    times = [p.stat().st_mtime for p in root.rglob("*")
             if p.is_file() and p.name not in skip and not p.name.startswith(".")]
    if not times:
        return ""
    return datetime.fromtimestamp(int(max(times)), tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_viewer(html: str) -> None:
    """psf.html as a build: the file, then its build.yaml. The manifest's commit and date are
    those of the last real change to the file; its `inputs_seen` is refreshed on every run, so
    the site knows this run has seen everything now under data/psf."""
    path, manifest = config.VIEWER_BUILD / "psf.html", config.VIEWER_BUILD / "build.yaml"
    changed = write_if_changed(path, html.encode("utf-8"))
    old = yaml.safe_load(manifest.read_text(encoding="utf-8")) if manifest.exists() else None
    seen = {"inputs": ["data/psf"], "inputs_seen": newest_input(config.PSF_ROOT)}
    if changed or not isinstance(old, dict):

        def git(*args: str) -> str:
            return subprocess.run(["git", "-C", str(config.REPO), *args],
                                  capture_output=True, text=True, check=True).stdout.strip()

        meta = {
            "id": "psf", "kind": "viewer", "title": "PSF explorer",
            "summary": "the latest PSF of every objective and light path, per scope",
            "file": "psf.html", **seen,
            "source": git("config", "--get", "remote.origin.url").removesuffix(".git"),
            "commit": git("rev-parse", "--short", "HEAD"),
            "built": date.today().isoformat(),
        }
    else:
        meta = {**old, **seen}
    write_if_changed(manifest, yaml.safe_dump(meta, sort_keys=False, allow_unicode=True).encode("utf-8"))


# --- inbox -----------------------------------------------------------------------------------

def import_inbox() -> list[Session]:
    """Copy each inbox folder named like a session into its raw/, adding files, never overwriting."""
    new = []
    if config.INBOX is None or not config.INBOX.exists():
        log(f"no inbox ({config.INBOX or 'none configured'})")
        return new
    for f in sorted(config.INBOX.iterdir()):
        if not f.is_dir():
            continue
        s = Session(config.PSF_ROOT / f.name)
        try:
            s.parts
        except ValueError as e:
            log(f"inbox: skipped {f.name} ({e})")
            continue
        added = 0
        for src in f.rglob("*"):
            if src.is_file():
                rel = src.relative_to(f)
                dst = (s.folder / rel) if rel.name == "session.yaml" and rel.parent == Path(".") else (s.raw / rel)
                if not dst.exists():
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(src, dst)
                    added += 1
        if added:
            log(f"inbox: {f.name}: {added} file(s) copied")
            new.append(s)
    return new
