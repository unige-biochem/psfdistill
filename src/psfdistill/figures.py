"""The two pictures of a session: the PSF cross-sections (shown on the page) and the bead selection
(for checking which beads went into the average)."""

from __future__ import annotations

import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

PAGE_WIDTH_PX = 700


def _png(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=100, metadata={"Software": None})
    plt.close(fig)
    return buf.getvalue()


def _section(psf: np.ndarray, voxel_nm, view: str, half_lat_nm: float, half_ax_nm: float, step_nm: float):
    """Central plane through the box centre, resampled to square pixels of step_nm."""
    nz, ny, nx = psf.shape
    vx, vy, vz = voxel_nm
    if view == "XY":
        plane, (sv, sh), (hv, hh) = psf[nz // 2], (vy, vx), (half_lat_nm, half_lat_nm)
    elif view == "XZ":
        plane, (sv, sh), (hv, hh) = psf[:, ny // 2, :], (vz, vx), (half_ax_nm, half_lat_nm)
    else:
        plane, (sv, sh), (hv, hh) = psf[:, :, nx // 2], (vz, vy), (half_ax_nm, half_lat_nm)
    cv, ch = plane.shape[0] / 2, plane.shape[1] / 2
    rows = cv + (np.arange(-hv, hv + step_nm / 2, step_nm)) / sv
    cols = ch + (np.arange(-hh, hh + step_nm / 2, step_nm)) / sh
    rr, cc = np.meshgrid(rows, cols, indexing="ij")
    img = ndi.map_coordinates(plane.astype(np.float64), [rr, cc], order=1, mode="constant")
    # z up, as one looks at a sample from the side: a channel focusing higher sits higher
    return img if view == "XY" else img[::-1]


def cross_sections(psfs: list[tuple[str, np.ndarray]], voxel_nm, fwhm_nm: list[list[float]], title: str) -> bytes:
    """One column per channel; XY, XZ and YZ through the box centre, square pixels, same scale."""
    lat = max(f[0] for f in fwhm_nm)
    ax_ = max(f[2] for f in fwhm_nm)
    half_lat = max(3 * lat, 1000.0)
    half_ax = max(3 * ax_, 2 * half_lat)
    n = len(psfs)
    col_px = PAGE_WIDTH_PX / n
    step = 2 * half_lat / (col_px * 0.92)
    h_xy, h_z = 2 * half_lat / step, 2 * half_ax / step
    top, label = 34, 14
    height = top + 3 * label + h_xy + 2 * h_z + 8
    fig = plt.figure(figsize=(PAGE_WIDTH_PX / 100, height / 100), facecolor="white")
    fig.text(0.5, 1 - 10 / height, title, ha="center", va="top", fontsize=9)
    for i, (tag, psf) in enumerate(psfs):
        y = top
        for view, h in (("XY", h_xy), ("XZ", h_z), ("YZ", h_z)):
            img = _section(psf, voxel_nm, view, half_lat, half_ax, step)
            img = img / max(img.max(), 1e-12)
            x0 = i * col_px + 0.04 * col_px
            ax = fig.add_axes([x0 / PAGE_WIDTH_PX, 1 - (y + label + h) / height, 0.92 * col_px / PAGE_WIDTH_PX, h / height])
            ax.imshow(img, cmap="magma", vmin=0, vmax=1, interpolation="nearest", aspect="equal")
            ax.axhline(img.shape[0] / 2 - 0.5, color="white", lw=0.4, alpha=0.35)
            ax.axvline(img.shape[1] / 2 - 0.5, color="white", lw=0.4, alpha=0.35)
            ax.set_xticks([]), ax.set_yticks([])
            fig.text((x0 + 2) / PAGE_WIDTH_PX, 1 - (y + label - 3) / height,
                     f"{tag} nm  {view}" if view == "XY" else view, fontsize=7.5, va="bottom")
            if view == "XY" and i == 0:
                bar_px = 1000 / step
                ax.plot([3, 3 + bar_px], [img.shape[0] - 4] * 2, color="white", lw=2)
                ax.text(3 + bar_px / 2, img.shape[0] - 7, "1 µm", color="white", fontsize=6.5, ha="center")
            y += label + h
    return _png(fig)


def selection(mip: np.ndarray, beads, crops_kept, crops_rejected, title: str, xz_aspect: float = 1.0) -> bytes:
    """Where the beads are and why each was kept or not, with examples of both."""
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
