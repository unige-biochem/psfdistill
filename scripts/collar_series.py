"""One picture of the 60x collar series: XZ through each PSF, and FWHM against the collar setting."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from psfdistill import config
from psfdistill.fit import fit_psf

lib = config.PSF_ROOT           # a facility series: needs the facility mode
series = sorted(f for f in (lib / "_extra").glob("2026-11-17_dudin_scope_sdc-nikon_60x-120-water_disk_collar-*")
                if f.is_dir())
ref = lib / "2026-11-16_dudin_scope_sdc-nikon_60x-120-water_disk"

rows = []
for f in series:
    doc = json.loads((f / "psf_488.json").read_text(encoding="utf-8"))
    rows.append((float(f.name.rsplit("-", 1)[1].replace("p", ".")), f, doc))
ref_doc = json.loads((ref / "psf_488.json").read_text(encoding="utf-8"))

fig = plt.figure(figsize=(11, 5.2))
gs = fig.add_gridspec(1, len(rows) + 2, width_ratios=[1] * len(rows) + [0.15, 2.2])
half_lat, half_ax = 1.5, 4.0
for k, (mm, f, doc) in enumerate(rows):
    psf = tifffile.imread(f / "psf_488.tif").astype(float)
    vx, vy, vz = (v / 1000 for v in doc["voxel_nm"])
    pz, py, px = fit_psf(psf, doc["voxel_nm"])["peak_index_zyx"]
    hx, hz = round(half_lat / vx), round(half_ax / vz)
    xz = psf[pz - hz:pz + hz + 1, py, px - hx:px + hx + 1]
    xz = np.clip(xz - np.median(psf[:, :, :3]), 0, None)
    ax = fig.add_subplot(gs[0, k])
    ax.imshow(np.sqrt(xz / xz.max())[::-1], cmap="magma", extent=(-half_lat, half_lat, -half_ax, half_ax), aspect="equal")
    ax.set_title(f"collar {mm:.2f} mm\nz FWHM {doc['fwhm_nm'][2]:.0f} nm", fontsize=9)
    ax.set_xticks([-1, 0, 1]); ax.tick_params(labelsize=7)
    if k == 0:
        ax.set_ylabel("z (µm)", fontsize=8)
    else:
        ax.set_yticks([])
    ax.set_xlabel("x (µm)", fontsize=8)

ax = fig.add_subplot(gs[0, -1])
mm = [r[0] for r in rows]
for i, (name, colour) in enumerate([("x", "#2f6fdf"), ("y", "#1d9a6c"), ("z", "#d9622b")]):
    ax.plot(mm, [r[2]["fwhm_nm"][i] for r in rows], "o-", color=colour, label=f"{name}, 2026-11-17")
    ax.axhline(ref_doc["fwhm_nm"][i], color=colour, ls=":", lw=1)
exp = rows[0][2]["expected_fwhm_nm"]
ax.axhline(exp[2], color="#d9622b", ls="--", lw=1, alpha=.6)
ax.axhline(exp[0], color="#2f6fdf", ls="--", lw=1, alpha=.6)
ax.set_xlabel("collar setting (mm)")
ax.set_ylabel("FWHM (nm), 488 nm")
ax.set_xticks(mm)
ax.set_ylim(0, None)
ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(0.0, 0.62), title="dotted: 2026-11-16 session (0.17)\ndashed: expected", title_fontsize=7)
ax.grid(alpha=.3)
fig.suptitle("Dudin SDC, 60x/1.20 water (MRD07602): collar series, TetraSpeck 200 nm, GFP channel, 2026-11-17", fontsize=10)
fig.tight_layout()
out = lib / "_extra" / "2026-11-17_dudin_scope_sdc-nikon_60x-120-water_disk_collar-series.png"
fig.savefig(out, dpi=1400 / 11)          # 1400 px wide: the site's image width
print(out)
