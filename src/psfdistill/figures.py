"""The two pictures of a session: the PSF cross-sections (shown on the page) and the bead selection
(for checking which beads went into the average)."""

from __future__ import annotations

import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from .session import tag_label

PAGE_WIDTH_PX = 700


def _png(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=100, metadata={"Software": None})
    plt.close(fig)
    return buf.getvalue()


def _section(psf: np.ndarray, view: str, h_lat: int, h_ax: int) -> np.ndarray:
    """Central plane through the box centre, cropped to +-h voxels; raw voxels, no resampling."""
    nz, ny, nx = psf.shape
    cz, cy, cx = nz // 2, ny // 2, nx // 2
    if view == "XY":
        return psf[cz, cy - h_lat:cy + h_lat + 1, cx - h_lat:cx + h_lat + 1]
    plane = psf[:, cy, :] if view == "XZ" else psf[:, :, cx]
    # z up, as one looks at a sample from the side: a channel focusing higher sits higher
    return plane[cz - h_ax:cz + h_ax + 1, cx - h_lat:cx + h_lat + 1][::-1]


def _zoom(lateral_voxels: int, max_px: int, v_lat: float, v_ax: float) -> tuple[int, int]:
    """Integer screen pixels per voxel, laterally and axially: as large as fits, with the true aspect
    (axial factor = lateral factor x v_ax / v_lat) to within 3 % if any factor allows it."""
    best = None
    for k in range(max(1, max_px // lateral_voxels), 0, -1):
        kz = max(1, round(k * v_ax / v_lat))
        err = abs(kz / k / (v_ax / v_lat) - 1)
        if err <= 0.03:
            return k, kz
        if best is None or err < best[2] - 1e-9:
            best = (k, kz, err)
    return best[:2]


def cross_sections(psfs: list[tuple[str, np.ndarray]], voxel_nm, fwhm_nm: list[list[float]], title: str) -> bytes:
    """One column per channel; XY, XZ and YZ through the box centre, same scale. Every voxel is a block
    of whole pixels pasted 1:1 (the page shows images at file size and cannot ask for pixelated scaling)."""
    vx, vy, vz = voxel_nm
    lat = max(f[0] for f in fwhm_nm)
    ax_ = max(f[2] for f in fwhm_nm)
    half_lat = max(3 * lat, 1000.0)
    half_ax = max(3 * ax_, 2 * half_lat)
    h_lat, h_ax = int(np.ceil(half_lat / vx)), int(np.ceil(half_ax / vz))
    n = len(psfs)
    col_px = PAGE_WIDTH_PX // n
    k, kz = _zoom(2 * h_lat + 1, int(col_px * 0.92), vx, vz)
    w, h_xy, h_z = (2 * h_lat + 1) * k, (2 * h_lat + 1) * k, (2 * h_ax + 1) * kz
    top, label, bottom = 34, 14, 8
    height = top + 3 * label + h_xy + 2 * h_z + bottom
    fig = plt.figure(figsize=(PAGE_WIDTH_PX / 100, height / 100), dpi=100, facecolor="white")
    fig.text(0.5, 1 - 10 / height, title, ha="center", va="top", fontsize=9)
    cmap = plt.get_cmap("magma")
    for i, (tag, psf) in enumerate(psfs):
        x0 = i * col_px + (col_px - w) // 2
        y = top
        for view, kv, rows_px in (("XY", k, h_xy), ("XZ", kz, h_z), ("YZ", kz, h_z)):
            img = _section(psf, view, h_lat, h_ax)
            img = img / max(img.max(), 1e-12)
            rgb = cmap(np.clip(img, 0, 1))[..., :3]
            rgb = np.repeat(np.repeat(rgb, kv, 0), k, 1)
            # crosshair through the middle of the centre voxel
            r, c = rgb.shape[0] // 2, rgb.shape[1] // 2
            rgb[r, :] = 0.65 * rgb[r, :] + 0.35
            rgb[:, c] = 0.65 * rgb[:, c] + 0.35
            if view == "XY" and i == 0:
                bar = int(round(1000 / vx * k))
                rgb[-6:-4, 4:4 + bar] = 1.0
                fig.text((x0 + 4 + bar / 2) / PAGE_WIDTH_PX, 1 - (y + label + rows_px - 8) / height, "1 µm",
                         color="white", fontsize=6.5, ha="center", va="bottom")
            fig.figimage(rgb, xo=x0, yo=height - (y + label + rows_px), origin="upper", resize=False)
            fig.text((x0 + 1) / PAGE_WIDTH_PX, 1 - (y + label - 3) / height,
                     f"{tag_label(tag)}  {view}" if view == "XY" else view, fontsize=7.5, va="bottom")
            y += label + rows_px
    return _png(fig)


def selection(mip: np.ndarray, beads, crops_kept, crops_rejected, title: str, xz_aspect: float = 1.0,
              field: tuple[float, float, float] | None = None) -> bytes:
    """Where the beads are and why each was kept or not, with examples of both. `field`: the central
    field the beads were taken from, (y, x, radius) in pixels."""
    colours = {"single": "#2ca02c", "brightness": "#d62728", "neighbour": "#ff7f0e", "other": "#7f7f7f"}

    def kind(b):
        if b.single:
            return "single"
        for r in ("brightness", "neighbour"):
            if r in b.reasons:
                return r
        return "other"

    real = [b for b in beads if "missing-channel" not in b.reasons]
    fig = plt.figure(figsize=(12, 8.6), facecolor="white")
    fig.suptitle(title, fontsize=10)
    ax = fig.add_axes([0.01, 0.30, 0.55, 0.64])
    lo, hi = np.percentile(mip, [1, 99.7])
    ax.imshow(mip, cmap="gray", vmin=lo, vmax=hi)
    for b in real:
        ax.plot(b.zyx_px[2], b.zyx_px[1], "o", mfc="none", mec=colours[kind(b)], ms=5, mew=0.8)
    if field and np.isfinite(field[2]):
        ax.add_patch(plt.Circle((field[1], field[0]), field[2], fill=False, ec="#1f77b4", lw=1, ls="--"))
    ax.set_xticks([]), ax.set_yticks([])
    counts = {k: sum(kind(b) == k for b in real) for k in colours}
    ax.set_title("  ".join(f"{k}: {v}" for k, v in counts.items()) + f"   (+{len(beads) - len(real)} faint, not in every channel)",
                 fontsize=8)
    ax = fig.add_axes([0.62, 0.62, 0.35, 0.3])
    rb = np.log2([b.relative_brightness for b in real])
    ax.hist(rb, bins=np.arange(-3, 5, 0.05), color="#555")
    ax.set_xlabel("brightness, log2 of the single-bead mode (1 = doublet)", fontsize=8)
    ax.set_title("brightness of the beads seen in every channel", fontsize=8)
    ax.tick_params(labelsize=7)
    ax = fig.add_axes([0.62, 0.33, 0.35, 0.2])
    reasons = {}
    for b in real:
        for r in b.reasons:
            reasons[r] = reasons.get(r, 0) + 1
    ax.barh(list(reasons), list(reasons.values()), color="#888")
    ax.set_title("reasons for rejection (a bead can have several)", fontsize=8)
    ax.tick_params(labelsize=7)
    for row, (label, crops) in enumerate((("kept", crops_kept), ("rejected", crops_rejected))):
        for k, (img, cap) in enumerate(crops[:12]):
            ax = fig.add_axes([0.01 + k * 0.082, 0.155 - row * 0.15, 0.075, 0.12])
            ax.imshow(img, cmap="magma", aspect=xz_aspect)
            ax.set_xticks([]), ax.set_yticks([])
            ax.set_title(cap, fontsize=6)
        fig.text(0.005, 0.28 - row * 0.15, f"{label}, XZ through the bead (examples)", fontsize=8)
    return _png(fig)
