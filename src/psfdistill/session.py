"""A PSF session: one objective, on one light path, on one microscope, on one day.

A session is a folder holding `raw/` (the acquisition, untouched) and `session.yaml` (what the
metadata cannot say). It is one of two kinds:

- **standalone**, any folder anywhere: `session.yaml` says what the analysis needs to know of the
  instrument, `na`, `immersion`, `modality` and, optionally, the excitation `lines`;
- **facility** (config.FACILITY, a folder under config.PSF_ROOT): the folder name carries the key,
  `<date>_<lab>_<kind>_<name>_<objective>_<path>`, and the scope's identity block, read from the
  site's registry.json in the library, says which objectives, paths and lines exist.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import yaml

from . import config
from .fit import IMMERSION_INDEX

OBJECTIVE_TAG = re.compile(r"^(\d+)x-(\d{3})-(air|oil|water|glycerol|silicone|multi)(-b)?$")
MODALITIES = ("widefield", "confocal")


class UnknownScope(LookupError):
    """No identity block for this slug in the registry."""


@cache
def registry() -> dict:
    """slug -> identity block, as the site's last publish wrote them."""
    return json.loads(config.REGISTRY.read_text(encoding="utf-8"))["items"]


@dataclass
class Session:
    folder: Path

    @property
    def name(self) -> str:
        return self.folder.name

    @property
    def facility(self) -> bool:
        """A session of the facility's library, keyed by its folder name; otherwise standalone."""
        return config.FACILITY and self.folder.resolve().is_relative_to(config.PSF_ROOT.resolve())

    @property
    def extra(self) -> bool:
        """A trial kept in data/psf/_extra/: never listed, run by name only."""
        return self.facility and self.folder.parent.name == "_extra"

    @property
    def parts(self) -> list[str]:
        parts = self.name.split("_")
        # a trial may say what sets it apart in a last field, `…_disk_collar-0p14`
        if self.extra and len(parts) == 7:
            parts = parts[:6]
        if len(parts) != 6 or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", parts[0]):
            raise ValueError(f"{self.name}: not <date>_<lab>_<kind>_<name>_<objective>_<path>")
        return parts

    # What a title or a table says the session is. Standalone, as session.yaml gives it.
    @property
    def date(self) -> str:
        return self.parts[0] if self.facility else str(self.yaml().get("date") or "")

    @property
    def scope(self) -> str:
        return "_".join(self.parts[1:4]) if self.facility else str(self.yaml().get("microscope") or "")

    @property
    def objective(self) -> str:
        if self.facility:
            return self.parts[4]
        y = self.yaml()
        return str(y.get("objective") or (f"NA {y['na']} {y.get('immersion') or ''}".strip() if y.get("na") else ""))

    @property
    def path(self) -> str:
        return self.parts[5] if self.facility else str(self.yaml().get("modality") or "")

    @property
    def raw(self) -> Path:
        return self.folder / "raw"

    @property
    def work(self) -> Path:
        return config.WORK / self.name if self.facility else self.folder / "work"

    def raw_mtime(self) -> float:
        return max((f.stat().st_mtime for f in self.raw.rglob("*") if f.is_file()), default=0)

    def input_mtime(self) -> float:
        """Latest change to what the analysis reads: raw/ and session.yaml."""
        y = self.folder / "session.yaml"
        return max(self.raw_mtime(), y.stat().st_mtime if y.exists() else 0)

    # What the theory needs: from the objective tag (facility) or session.yaml (standalone).
    # None when not known: the PSF is still measured, only not compared with the theory.
    @property
    def na(self) -> float | None:
        if self.facility:
            return int(OBJECTIVE_TAG.match(self.objective).group(2)) / 100
        na = self.yaml().get("na")
        return float(na) if isinstance(na, (int, float)) and na > 0 else None

    @property
    def immersion(self) -> str | None:
        if self.facility:
            imm = OBJECTIVE_TAG.match(self.objective).group(3)
            if imm == "multi":
                imm = self.yaml().get("collar")
        else:
            imm = str(self.yaml().get("immersion") or "").lower()
        return imm if imm in IMMERSION_INDEX else None      # a multi-immersion collar left `unknown`: no theory

    @property
    def modality(self) -> str:
        """The theory to compare with (theory_fwhm_nm). A spinning disk's pinholes are about one Airy
        unit: widefield-like resolution. A point scanner (path `confocal…`, or `modality: confocal`
        standalone) takes the confocal values, unless session.yaml gives `pinhole_au` of 1 or more,
        which resolves like widefield too."""
        if not self.path.startswith("confocal"):
            return "widefield"
        au = self.yaml().get("pinhole_au")
        return "widefield" if isinstance(au, (int, float)) and au >= 1 else "confocal"

    @property
    def lines(self) -> list[int]:
        """The excitation lines, to name the channels: the scope's identity block (facility) or
        `lines` in session.yaml (standalone); empty if not declared."""
        if self.facility:
            try:
                return list(self.identity().get("lines") or [])
            except UnknownScope:
                return []
        return [int(l) for l in self.yaml().get("lines") or []]

    @staticmethod
    def identity_of(scope: str) -> dict:
        try:
            return registry()[scope]
        except KeyError:
            raise UnknownScope(scope) from None

    def identity(self) -> dict:
        return self.identity_of(self.scope)

    def check(self) -> list[str]:
        """Problems with the session's key and description; empty when fine."""
        problems = []
        has_yaml = (self.folder / "session.yaml").exists()
        if has_yaml and not isinstance(self.yaml().get("bead_nm"), (int, float)):
            problems.append("session.yaml has no numeric bead_nm: no expected FWHM")
        if not self.facility:
            if not has_yaml:
                return problems
            y = self.yaml()
            if self.na is None:
                problems.append("session.yaml has no numeric na: no theoretical FWHM")
            if self.immersion is None:
                problems.append(f"session.yaml immersion should be one of {', '.join(IMMERSION_INDEX)}: "
                                "no theoretical FWHM")
            if y.get("modality") not in MODALITIES:
                problems.append(f"session.yaml modality should be one of {', '.join(MODALITIES)} "
                                "(a spinning disk is widefield)")
            return problems
        if not OBJECTIVE_TAG.match(self.objective):
            problems.append(f"objective tag {self.objective!r} does not parse")
        try:
            ident = self.identity()
        except UnknownScope:
            return problems + [f"no scope {self.scope} in the site's registry.json — publish the site?"]
        if self.objective not in (ident.get("objectives") or {}):
            problems.append(f"{self.scope} declares no objective {self.objective}")
        if self.path not in (ident.get("paths") or {}):
            problems.append(f"{self.scope} declares no path {self.path}")
        return problems

    def yaml(self) -> dict:
        f = self.folder / "session.yaml"
        return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.exists() else {}


def valid_tag(tag) -> bool:
    """A channel tag: the excitation in nm, `488`, or `577-647` with the emission centre."""
    return bool(re.fullmatch(r"\d{3,4}(-\d{3,4})?", str(tag)))


def tag_nm(tag: str) -> int:
    """The excitation wavelength of a channel tag: `488`, or `577-647` when two channels of a session
    share a line and the emission filter's centre tells them apart."""
    return int(str(tag).split("-")[0])


def tag_key(tag: str) -> tuple[int, int]:
    """Sort key of a channel tag: by excitation, then emission."""
    ex, _, em = str(tag).partition("-")
    return int(ex), int(em or 0)


def tag_label(tag: str) -> str:
    ex, _, em = str(tag).partition("-")
    return f"{ex} nm, em {em}" if em else f"{ex} nm"


def channel_tag(lines: list[int], excitation_nm: float | None, name: str = "",
                emission_nm: float | None = None) -> str:
    """Excitation wavelength in nm, snapped to the scope's light lines when they are known.

    Without an excitation wavelength in the metadata, the first three-digit number of the channel
    name is taken (SlideBook names its channels after the laser line: c488s); failing that, the
    scope's line just below the emission (NIS-Elements names a channel after its filter set, `FITC`,
    and gives only the emission: 525 nm on Dobby is the 488 line).
    """
    if excitation_nm is None:
        m = re.search(r"(?<!\d)(\d{3})(?!\d)", name or "")
        if m:
            # snapped like a metadata value: `Alx647` on a 640 line is 640
            return str(min(lines, key=lambda l: abs(l - int(m.group(1))))) if lines else m.group(1)
        below = [l for l in lines if emission_nm and l < emission_nm]
        if below:
            return str(max(below))
        raise ValueError(f"channel {name!r}: no excitation in the metadata, no wavelength in its name "
                         "and no known line below its emission; write `channels:` in session.yaml by hand"
                         " (or, standalone, the microscope's `lines:`)")
    if lines:
        return str(min(lines, key=lambda l: abs(l - excitation_nm)))
    return str(int(round(excitation_nm)))


def draft_yaml(session: Session, meta: dict, acquisition_file: str, series: int) -> str:
    """A session.yaml with what the raw metadata gives; the rest is left for a person to add."""
    channels = {}
    lines = session.lines
    unnamed = []
    for ch in meta["channels"]:
        try:
            tag = channel_tag(lines, ch["excitation_nm"], ch["name"], ch.get("emission_nm"))
        except ValueError:
            # keyed by its raw name, which the run refuses (valid_tag) until a person writes the line
            tag = str(ch["name"])
            unnamed.append(tag)
        entry = {"name": ch["name"]}
        if ch.get("emission_nm"):
            entry["emission_nm"] = int(round(ch["emission_nm"]))
        if ch.get("fluor"):
            entry["fluor"] = ch["fluor"]
        channels[tag] = entry
    tagged = [t for t in channels if valid_tag(t)]
    reference = min(tagged, key=lambda t: abs(tag_nm(t) - 488)) if tagged else next(iter(channels))
    doc = {
        "beads": "TetraSpeck",
        "bead_nm": 200,                     # the facility's beads: 200 nm TetraSpeck, always
        "reference_channel": reference,
        "acquisition": {"file": acquisition_file, "series": series},
        "channels": channels,
    }
    if meta["voxel_um"][2] is None:
        doc["z_step_um"] = None             # the raw file gives no z spacing: a person fills it in
    head = ("# Drafted by psfdistill from the raw metadata. Check it, and add what it cannot know:\n"
            "# operator, mounting, temperature_c, collar (if the objective has one; `unknown` if not noted), notes;\n"
            "# z_step_um, the z spacing in µm, when the raw file gives none (drafted empty then).\n")
    if unnamed:
        head += (f"# The metadata gives no excitation for {', '.join(unnamed)}: replace each such key under\n"
                 "# `channels:` (and reference_channel) with its excitation line in nm, e.g. '488'.\n")
    if not session.facility:
        doc = {**standalone_identity(meta, lines), **doc}
        head += ("#\n# Standalone: the microscope is described here.\n"
                 "#   na, immersion   of the objective (immersion: air, water, silicone, glycerol or oil)\n"
                 "#   modality        widefield (a spinning disk included) or confocal (a point scanner;\n"
                 "#                   add pinhole_au, the pinhole in Airy units, if you know it)\n"
                 "#   lines           the excitation lines in nm, to name the channels; optional\n"
                 "#   beads, bead_nm  the beads and their diameter in nm: check them, they are a guess\n"
                 "# microscope, objective and date are only shown in the figures' titles.\n")
    return head + yaml.safe_dump(doc, sort_keys=False, allow_unicode=True)


OME_IMMERSION = {"oil": "oil", "water": "water", "waterdipping": "water", "air": "air",
                 "glycerol": "glycerol", "silicone": "silicone"}


def standalone_identity(meta: dict, lines: list[int]) -> dict:
    """What a standalone session.yaml says of the microscope, prefilled from the metadata where it can."""
    obj = meta.get("objective") or {}
    imm = OME_IMMERSION.get(str(obj.get("immersion") or "").lower())
    if imm is None:
        # NIS-Elements leaves the OME field empty but names it: `Plan Apo λ 100x Oil`
        m = re.search(r"\b(oil|water|silicone|glycerol)\b", str(obj.get("model") or ""), re.I)
        imm = m.group(1).lower() if m else None
    date = str(meta.get("acquisition_date") or "")[:10] or None
    if date is None and meta.get("file") and Path(meta["file"]).exists():
        from datetime import date as _date
        date = _date.fromtimestamp(Path(meta["file"]).stat().st_mtime).isoformat()   # when the file was written
    label = obj.get("model") or (f"{obj['magnification']:g}x" if obj.get("magnification") else None)
    return {"date": date, "microscope": None, "objective": label, "na": obj.get("na"), "immersion": imm,
            "modality": None, "lines": lines}


def sessions() -> list[Session]:
    """The facility's sessions, in its library; none standalone."""
    if not config.FACILITY or not config.PSF_ROOT.exists():
        return []
    out = []
    for f in sorted(config.PSF_ROOT.iterdir()):
        if f.is_dir() and not f.name.startswith("_"):
            try:
                Session(f).parts
            except ValueError:
                continue
            out.append(Session(f))
    return out
