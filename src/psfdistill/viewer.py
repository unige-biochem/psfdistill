"""psf.html: the viewer, with every analysed session built in.

SharePoint opens library HTML sealed (no network, no relative links), so the data travels inside
the page: per channel, a crop of XY planes around the box centre (for the z slider), the central
XZ and YZ planes, and the three line profiles through the peak with their fits. Intensities are
normalised to the channel's peak and stored as uint16, base64.
"""

from __future__ import annotations

import base64
import json
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

import numpy as np
import tifffile

from . import config
from .fit import fit_psf
from .session import sessions, tag_key

TEMPLATE = Path(__file__).with_name("viewer.html")


def _b64(a: np.ndarray) -> str:
    q = np.round(np.clip(a, 0, 1) * 65535).astype("<u2")
    return base64.b64encode(q.tobytes()).decode("ascii")


def folder_url(folder: Path) -> str:
    """SharePoint's folder view of a library folder. A bare folder URL goes through a redirect that the
    sealed frame mangles; AllItems.aspx?id=<server-relative path> does not."""
    site = urlsplit(config.LIBRARY_URL)
    rel = "/".join(folder.relative_to(config.LIBRARY).parts)
    server_path = unquote(site.path) + "/" + rel
    return f"{config.LIBRARY_URL}/Forms/AllItems.aspx?id={quote(server_path, safe='')}"


def _session(s) -> dict | None:
    jsons = sorted(s.folder.glob("psf_*.json"), key=lambda f: tag_key(f.stem.split("_")[1]))
    if not jsons:
        return None
    docs = {f.stem.split("_")[1]: json.loads(f.read_text(encoding="utf-8")) for f in jsons}
    first = next(iter(docs.values()))
    vx, vy, vz = first["voxel_nm"]
    lat = max(d["fwhm_nm"][0] for d in docs.values())
    ax = max(d["fwhm_nm"][2] for d in docs.values())
    channels = []
    crop = None
    for tag, d in docs.items():
        psf = tifffile.imread(s.folder / f"psf_{tag}.tif").astype(np.float64)
        nz, ny, nx = psf.shape
        cz, cy, cx = nz // 2, ny // 2, nx // 2
        hx = min(int(round(5 * lat / vx)), cx - 1)
        hz = min(int(round(4 * ax / vz)), cz - 1)
        psf = psf / psf.max()
        box = psf[cz - hz:cz + hz + 1, cy - hx:cy + hx + 1, cx - hx:cx + hx + 1]
        crop = [2 * hx + 1, 2 * hx + 1, 2 * hz + 1]
        fit = fit_psf(psf, d["voxel_nm"])
        pz, py, px = fit["peak_index_zyx"]
        lines = {"x": psf[pz, py, :], "y": psf[pz, :, px], "z": psf[:, py, px]}
        profiles = {}
        for axis, line in lines.items():
            p = fit["profiles"][axis]
            profiles[axis] = {"values": [round(float(v), 4) for v in line], "centre": len(line) / 2,
                              "fit": [round(v, 5) for v in p["params"]], "fit_range": p["fit_range"]}
        channels.append({
            "tag": tag,
            "fwhm_nm": d["fwhm_nm"], "theory_fwhm_nm": d.get("theory_fwhm_nm"),
            "expected_fwhm_nm": d.get("expected_fwhm_nm"), "shift_nm": d["shift_nm"],
            "r2": d["r2"],
            "xy": _b64(box),                                   # (z, y, x), z from low to high
            "xz": _b64(box[::-1, hx, :]),                      # z up: first row is the top
            "yz": _b64(box[::-1, :, hx]),
            "profiles": profiles,
        })
    y = s.yaml()
    return {
        "name": s.name, "key": f"{s.scope}|{s.objective}|{s.path}", "date": s.date,
        "reference": str(y.get("reference_channel", "")), "beads": first["beads"], "bead_nm": first.get("bead_nm"),
        "voxel_nm": [vx, vy, vz], "crop": crop,
        "profile_half_nm": [round(3 * lat), round(3 * ax)],
        "method": first["method"], "version": first["version"],
        "folder_url": folder_url(s.folder), "raw_url": folder_url(s.raw),
        "channels": channels,
    }


def build() -> str:
    data = {"sessions": [d for d in (_session(s) for s in sessions()) if d]}
    blob = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    return TEMPLATE.read_text(encoding="utf-8").replace("/*DATA*/null", blob, 1)
