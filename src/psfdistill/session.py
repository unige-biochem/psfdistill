"""A PSF session: one objective, on one light path, on one scope, on one day.

The folder name carries the key, `<date>_<lab>_<kind>_<name>_<objective>_<path>`; the scope's
identity block (read from the site's registry.json in the library) says which objectives and paths
exist; `session.yaml`, written by hand, says what the metadata cannot.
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
    def extra(self) -> bool:
        """A trial kept in data/psf/_extra/: never listed, run by name only."""
        return self.folder.parent.name == "_extra"

    @property
    def parts(self) -> list[str]:
        parts = self.name.split("_")
        # a trial may say what sets it apart in a last field, `…_disk_collar-0p14`
        if self.extra and len(parts) == 7:
            parts = parts[:6]
        if len(parts) != 6 or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", parts[0]):
            raise ValueError(f"{self.name}: not <date>_<lab>_<kind>_<name>_<objective>_<path>")
        return parts

    date = property(lambda s: s.parts[0])
    scope = property(lambda s: "_".join(s.parts[1:4]))
    objective = property(lambda s: s.parts[4])
    path = property(lambda s: s.parts[5])

    @property
    def raw(self) -> Path:
        return self.folder / "raw"

    @property
    def work(self) -> Path:
        return config.WORK / self.name

    def raw_mtime(self) -> float:
        return max((f.stat().st_mtime for f in self.raw.rglob("*") if f.is_file()), default=0)

    def input_mtime(self) -> float:
        """Latest change to what the analysis reads: raw/ and session.yaml."""
        y = self.folder / "session.yaml"
        return max(self.raw_mtime(), y.stat().st_mtime if y.exists() else 0)

    @property
    def na(self) -> float:
        return int(OBJECTIVE_TAG.match(self.objective).group(2)) / 100

    @property
    def immersion(self) -> str | None:
        imm = OBJECTIVE_TAG.match(self.objective).group(3)
        if imm == "multi":
            imm = self.yaml().get("collar")
        return imm if imm in IMMERSION_INDEX else None      # a multi-immersion collar left `unknown`: no theory

    @property
    def modality(self) -> str:
        """The theory to compare with (theory_fwhm_nm). A spinning disk's pinholes are about one Airy
        unit: widefield-like resolution. A point scanner (path `confocal…`) takes the confocal values,
        unless session.yaml gives `pinhole_au` of 1 or more, which resolves like widefield too."""
        if not self.path.startswith("confocal"):
            return "widefield"
        au = self.yaml().get("pinhole_au")
        return "widefield" if isinstance(au, (int, float)) and au >= 1 else "confocal"

    @staticmethod
    def identity_of(scope: str) -> dict:
        try:
            return registry()[scope]
        except KeyError:
            raise UnknownScope(scope) from None

    def identity(self) -> dict:
        return self.identity_of(self.scope)

    def check(self) -> list[str]:
        """Problems with the key against the scope's identity block; empty when fine."""
        problems = []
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
        if (self.folder / "session.yaml").exists() and not isinstance(self.yaml().get("bead_nm"), (int, float)):
            problems.append("session.yaml has no numeric bead_nm: no expected FWHM")
        return problems

    def yaml(self) -> dict:
        f = self.folder / "session.yaml"
        return yaml.safe_load(f.read_text(encoding="utf-8")) if f.exists() else {}


def scope_lines(scope: str) -> list[int]:
    """The scope's excitation lines (`lines` in its identity block), empty if not declared."""
    try:
        return list(Session.identity_of(scope).get("lines") or [])
    except UnknownScope:
        return []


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


def channel_tag(scope: str, excitation_nm: float | None, name: str = "",
                emission_nm: float | None = None) -> str:
    """Excitation wavelength in nm, snapped to the scope's light lines when they are known.

    Without an excitation wavelength in the metadata, the first three-digit number of the channel
    name is taken (SlideBook names its channels after the laser line: c488s); failing that, the
    scope's line just below the emission (NIS-Elements names a channel after its filter set, `FITC`,
    and gives only the emission: 525 nm on Dobby is the 488 line).
    """
    lines = scope_lines(scope)
    if excitation_nm is None:
        m = re.search(r"(?<!\d)(\d{3})(?!\d)", name or "")
        if m:
            # snapped like a metadata value: `Alx647` on a 640 line is 640
            return str(min(lines, key=lambda l: abs(l - int(m.group(1))))) if lines else m.group(1)
        below = [l for l in lines if emission_nm and l < emission_nm]
        if below:
            return str(max(below))
        raise ValueError(f"channel {name!r}: no excitation in the metadata, no wavelength in its name "
                         "and no scope line below its emission; write `channels:` in session.yaml by hand")
    if lines:
        return str(min(lines, key=lambda l: abs(l - excitation_nm)))
    return str(int(round(excitation_nm)))


def draft_yaml(session: Session, meta: dict, acquisition_file: str, series: int) -> str:
    """A session.yaml with what the raw metadata gives; the rest is left for a person to add."""
    channels = {}
    for ch in meta["channels"]:
        tag = channel_tag(session.scope, ch["excitation_nm"], ch["name"], ch.get("emission_nm"))
        entry = {"name": ch["name"]}
        if ch.get("emission_nm"):
            entry["emission_nm"] = int(round(ch["emission_nm"]))
        if ch.get("fluor"):
            entry["fluor"] = ch["fluor"]
        channels[tag] = entry
    reference = min(channels, key=lambda t: abs(tag_nm(t) - 488))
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
    return head + yaml.safe_dump(doc, sort_keys=False, allow_unicode=True)


def sessions() -> list[Session]:
    if not config.PSF_ROOT.exists():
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
