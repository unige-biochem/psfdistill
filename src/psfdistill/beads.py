"""Bead detection and single-bead selection.

The stack is (z, c, y, x). Beads of a PSF slide sit in one layer on the coverslip, so they are
detected on the z projection of a band-passed reference channel, which keeps the out-of-focus
rings of a widefield PSF from being taken for beads, and each one is then located in 3D.

Every detection is kept, the faint ones included: they are what makes a bright bead's
neighbourhood crowded. Selection then only flags, through `reasons`, why a detection is not
used as a single bead.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.spatial import cKDTree


@dataclass
class Params:
    detection_snr: float = 8.0          # band-passed peak over its noise, for a detection at all
    lateral_sigma_um: float = 0.2       # band-pass: about the in-focus PSF sigma
    axial_sigma_um: float = 0.5
    isolation_um: float = 3.0           # no other detection closer than this, laterally ...
    neighbour_min_brightness: float = 0.1   # ... unless fainter than this x a single bead
    xy_margin_um: float = 2.0           # from the image border
    z_margin_um: float = 3.0            # focus at least this far from the first and last slice
    brightness_range: tuple[float, float] = (0.6, 1.45)   # x the single-bead mode
    width_tolerance: float = 0.2        # lateral sigma within +-20 % of the population median
    max_ellipticity: float = 0.25       # 1 - minor/major lateral axis
    min_channel_snr: float = 5.0        # a TetraSpeck bead must show in every channel
    shift_tolerance_um: float = 0.15    # per-channel position within this of the population shift
    min_template_ncc: float = 0.9       # resemblance to the median bead, robustly rescaled below
    saturation: int | None = None       # raw value meaning saturated; None = dtype max
    # The central field only, where the PSF is at its best: off-axis aberrations and lateral colour
    # grow towards the edge and would widen the median. A fraction of the image width, so every
    # objective is measured over the same part of its field. None: the whole field.
    field_fraction: float | None = 0.25     # radius, x the image width
    max_beads: int | None = 200         # the single beads nearest the centre; more add little to a median


def field_radius_um(shape_yx, voxel_um, p: Params) -> float:
    """Radius of the central field, µm."""
    ny, nx = shape_yx
    return np.inf if p.field_fraction is None else p.field_fraction * min(ny * voxel_um[1], nx * voxel_um[0])


def off_axis_um(zyx_px, shape_yx, voxel_um) -> float:
    """Lateral distance from the image centre, µm."""
    ny, nx = shape_yx
    return float(np.hypot((zyx_px[1] - (ny - 1) / 2) * voxel_um[1], (zyx_px[2] - (nx - 1) / 2) * voxel_um[0]))


@dataclass
class Bead:
    zyx_px: np.ndarray                  # sub-pixel centre, reference channel, pixel indices
    sigma_px: np.ndarray                # fitted Gaussian sigma (z, y, x)
    ellipticity: float
    amplitude: float
    channel_zyx_px: np.ndarray          # (C, 3) fitted centre per channel
    channel_brightness: np.ndarray      # (C,) background-subtracted sum in the focal disc
    channel_snr: np.ndarray             # (C,)
    saturated: bool
    nn_um: float = np.inf               # nearest other detection, lateral
    relative_brightness: float = np.nan     # geometric mean over channels, x the single-bead mode
    template_ncc: float = np.nan
    reasons: list[str] = field(default_factory=list)

    @property
    def single(self) -> bool:
        return not self.reasons


def _robust_sigma(a: np.ndarray) -> float:
    a = a[np.isfinite(a)]
    return 1.4826 * float(np.median(np.abs(a - np.median(a))))


def _mode_log(values: np.ndarray) -> float:
    """Mode of a positive population, from a Gaussian kernel density of its logarithm."""
    v = np.log(values[values > 0])
    grid = np.linspace(v.min(), v.max(), 512)
    bw = 0.9 * min(v.std(), _robust_sigma(v)) * len(v) ** -0.2
    dens = np.exp(-0.5 * ((grid[:, None] - v[None, :]) / bw) ** 2).sum(1)
    return float(np.exp(grid[dens.argmax()]))


def repair_bad_planes(stack: np.ndarray, rel_tol: float = 0.1) -> list[tuple[int, int]]:
    """Replace, in place, the planes whose median departs from that of their neighbours.

    A widefield z-stack changes slowly from plane to plane, so a plane whose median is off by more
    than `rel_tol` (over the background) is a glitch - a saturated frame, a frame taken before the
    light came on - and it is replaced by the mean of the nearest good planes. Returns (z, c) pairs.
    """
    nz, nc = stack.shape[:2]
    bad = []
    for c in range(nc):
        med = np.array([np.median(stack[z, c, ::4, ::4]) for z in range(nz)], dtype=float)
        ref = ndi.median_filter(med, size=7, mode="mirror")
        for z in np.nonzero(np.abs(med - ref) > rel_tol * ref)[0]:
            bad.append((int(z), c))
    bad_set = set(bad)
    for z, c in bad:
        good = [k for k in (z - 1, z + 1, z - 2, z + 2) if 0 <= k < nz and (k, c) not in bad_set]
        good = good[:2] if len(good) >= 2 else good
        if good:
            stack[z, c] = np.mean([stack[k, c] for k in good], axis=0).astype(stack.dtype)
    return bad


def bandpass(vol: np.ndarray, voxel_um, p: Params) -> np.ndarray:
    sz, sy, sx = p.axial_sigma_um / voxel_um[2], p.lateral_sigma_um / voxel_um[1], p.lateral_sigma_um / voxel_um[0]
    v = vol.astype(np.float32)
    return ndi.gaussian_filter(v, (sz, sy, sx)) - ndi.gaussian_filter(v, (4 * sz, 4 * sy, 4 * sx))


def detect(ref: np.ndarray, voxel_um, p: Params) -> np.ndarray:
    """(N, 3) integer z, y, x of every bead-like peak of the reference channel."""
    bp = bandpass(ref, voxel_um, p)
    mip = bp.max(0)
    noise = _robust_sigma(mip)
    r = max(2, int(round(2 * p.lateral_sigma_um / voxel_um[0])))
    peaks = (mip == ndi.maximum_filter(mip, size=2 * r + 1)) & (mip > np.median(mip) + p.detection_snr * noise)
    ys, xs = np.nonzero(peaks)
    zs = bp[:, ys, xs].argmax(0)
    return np.stack([zs, ys, xs], 1)


def _gauss3d(params, zz, yy, xx):
    a, b, z0, y0, x0, sz, sy, sx = params
    return b + a * np.exp(-0.5 * (((zz - z0) / sz) ** 2 + ((yy - y0) / sy) ** 2 + ((xx - x0) / sx) ** 2))


def _fit(crop: np.ndarray, guess_sigma):
    """3D Gaussian with offset; returns (amplitude, background, zyx in crop px, sigma zyx)."""
    zz, yy, xx = np.indices(crop.shape, dtype=np.float32)
    c = np.array(crop.shape) // 2
    b0 = float(np.percentile(crop, 20))
    x0 = [float(crop.max() - b0), b0, *c, *guess_sigma]
    lo = [0, -np.inf, 0, 0, 0, 0.3, 0.3, 0.3]
    hi = [np.inf, np.inf, *(np.array(crop.shape) - 1), *(np.array(crop.shape) / 2)]
    res = least_squares(lambda q: (_gauss3d(q, zz, yy, xx) - crop).ravel(), x0, bounds=(lo, hi), method="trf")
    q = res.x
    return q[0], q[1], q[2:5], q[5:8]


def measure(stack: np.ndarray, peaks: np.ndarray, voxel_um, ref_channel: int, p: Params) -> list[Bead]:
    """Fit and measure every detection in every channel."""
    nz, nc, ny, nx = stack.shape
    sat = p.saturation if p.saturation is not None else np.iinfo(stack.dtype).max
    hz = max(3, int(round(3 * p.axial_sigma_um / voxel_um[2])))
    hxy = max(3, int(round(4 * p.lateral_sigma_um / voxel_um[0])))
    guess = (p.axial_sigma_um * 2 / voxel_um[2], p.lateral_sigma_um / voxel_um[1], p.lateral_sigma_um / voxel_um[0])
    disc_r = 3 * p.lateral_sigma_um / voxel_um[0]
    # Each channel's background and noise, from a far-from-bead percentile of the whole stack.
    sub = stack[::8, :, ::8, ::8]
    bg = np.median(sub, axis=(0, 2, 3)).astype(np.float64)
    beads = []
    for z, y, x in peaks:
        sl = (slice(max(z - hz, 0), z + hz + 1), slice(max(y - hxy, 0), y + hxy + 1), slice(max(x - hxy, 0), x + hxy + 1))
        origin = np.array([s.start for s in sl], dtype=float)
        czyx = np.full((nc, 3), np.nan)
        bright = np.zeros(nc)
        snr = np.zeros(nc)
        saturated = False
        ref_fit = None
        for c in range(nc):
            crop = stack[sl[0], c, sl[1], sl[2]].astype(np.float32)
            if crop.size == 0 or min(crop.shape) < 3:
                continue
            saturated |= bool((crop >= sat).any())
            try:
                a, b, zyx, sig = _fit(crop, guess)
            except Exception:
                continue
            czyx[c] = origin + zyx
            # Brightness: background-subtracted sum over a disc in the plane of best focus. In
            # widefield every plane carries the bead's whole signal, so the in-focus disc is a fair
            # measure; a doublet comes out twice as bright.
            zf = int(round(np.clip(zyx[0], 0, crop.shape[0] - 1)))
            plane = crop[zf]
            yy, xx = np.indices(plane.shape)
            disc = (yy - zyx[1]) ** 2 + (xx - zyx[2]) ** 2 <= disc_r ** 2
            ring = ((yy - zyx[1]) ** 2 + (xx - zyx[2]) ** 2 > (1.5 * disc_r) ** 2)
            local_bg = float(np.median(plane[ring])) if ring.any() else b
            bright[c] = float((plane[disc] - local_bg).sum())
            noise = _robust_sigma(plane[ring]) if ring.sum() > 10 else np.sqrt(max(bg[c], 1))
            snr[c] = a / max(noise, 1e-6)
            if c == ref_channel:
                ref_fit = (a, zyx, sig)
        if ref_fit is None:
            continue
        a, zyx, sig = ref_fit
        # Lateral ellipticity from the second moments of the in-focus plane, which a sum of two
        # Gaussians shows better than an axis-aligned fit would.
        zf = int(round(np.clip(zyx[0], 0, sl[0].stop - sl[0].start - 1)))
        plane = stack[sl[0], ref_channel, sl[1], sl[2]][zf].astype(np.float64)
        plane = np.clip(plane - np.percentile(plane, 30), 0, None)
        yy, xx = np.indices(plane.shape)
        m = plane.sum()
        cy, cx = (plane * yy).sum() / m, (plane * xx).sum() / m
        cov = np.array([[(plane * (yy - cy) ** 2).sum(), (plane * (yy - cy) * (xx - cx)).sum()],
                        [(plane * (yy - cy) * (xx - cx)).sum(), (plane * (xx - cx) ** 2).sum()]]) / m
        ev = np.sqrt(np.clip(np.linalg.eigvalsh(cov), 1e-9, None))
        beads.append(Bead(zyx_px=origin + zyx, sigma_px=np.asarray(sig), ellipticity=float(1 - ev[0] / ev[1]),
                          amplitude=float(a), channel_zyx_px=czyx, channel_brightness=bright,
                          channel_snr=snr, saturated=saturated))
    return beads


def _template_ncc(stack, beads: list[Bead], ref_channel: int, voxel_um, p: Params) -> None:
    """Normalised cross-correlation of each bead with the median of the provisional singles."""
    hz = max(4, int(round(4 * p.axial_sigma_um / voxel_um[2])))
    hxy = max(4, int(round(6 * p.lateral_sigma_um / voxel_um[0])))
    nz, _, ny, nx = stack.shape
    crops, idx = [], []
    for i, b in enumerate(beads):
        z, y, x = np.round(b.zyx_px).astype(int)
        if z - hz < 0 or z + hz >= nz or y - hxy < 0 or y + hxy >= ny or x - hxy < 0 or x + hxy >= nx:
            continue
        c = stack[z - hz:z + hz + 1, ref_channel, y - hxy:y + hxy + 1, x - hxy:x + hxy + 1].astype(np.float32)
        c = c - np.median(c)
        c /= max(c.max(), 1e-6)
        crops.append(c)
        idx.append(i)
    if not crops:
        return
    crops = np.stack(crops)
    good = np.array([not beads[i].reasons for i in idx])
    template = np.median(crops[good] if good.sum() >= 5 else crops, axis=0)
    t = (template - template.mean()) / template.std()
    for k, i in enumerate(idx):
        c = crops[k]
        beads[i].template_ncc = float(((c - c.mean()) / max(c.std(), 1e-9) * t).mean())


def select(stack: np.ndarray, beads: list[Bead], voxel_um, ref_channel: int, p: Params) -> dict:
    """Flag, in `reasons`, every bead that should not be averaged. Returns the population figures."""
    nz, nc, ny, nx = stack.shape
    vz, vy, vx = voxel_um[2], voxel_um[1], voxel_um[0]
    radius = field_radius_um((ny, nx), voxel_um, p)
    for b in beads:
        z, y, x = b.zyx_px
        if off_axis_um(b.zyx_px, (ny, nx), voxel_um) > radius:
            b.reasons.append("off-centre")
        if min(y * vy, (ny - 1 - y) * vy, x * vx, (nx - 1 - x) * vx) < p.xy_margin_um:
            b.reasons.append("border")
        if min(z * vz, (nz - 1 - z) * vz) < p.z_margin_um:
            b.reasons.append("z-edge")
        if b.saturated:
            b.reasons.append("saturated")
        if (b.channel_snr < p.min_channel_snr).any() or np.isnan(b.channel_zyx_px).any():
            b.reasons.append("missing-channel")

    # Population figures from the detections seen in every channel and not saturated: the beads.
    pool = [b for b in beads if not {"missing-channel", "off-centre"} & set(b.reasons) and not b.saturated]
    if len(pool) < 5:
        pool = beads
    mode = np.array([_mode_log(np.array([b.channel_brightness[c] for b in pool])) for c in range(nc)])
    sig_lat = np.array([np.sqrt(b.sigma_px[1] * b.sigma_px[2]) for b in pool])
    sig_med = float(np.median(sig_lat))
    shifts = np.array([(b.channel_zyx_px - b.zyx_px) * [vz, vy, vx] for b in pool])   # (n, C, 3) um
    shift_med = np.nanmedian(shifts, axis=0)
    for b in beads:
        rel = b.channel_brightness / mode
        b.relative_brightness = float(np.exp(np.mean(np.log(np.clip(rel, 1e-3, None)))))

    # Crowding: only a neighbour bright enough to show in the average counts. The faint specks
    # stuck on the glass are left to the per-voxel median of the averaging.
    pos_um = np.array([[b.zyx_px[1] * vy, b.zyx_px[2] * vx] for b in beads])
    bright = np.array([b.relative_brightness >= p.neighbour_min_brightness for b in beads])
    if bright.sum() > 1:
        tree = cKDTree(pos_um[bright])
        d, _ = tree.query(pos_um, k=2)
        for b, is_bright, dd in zip(beads, bright, d):
            b.nn_um = float(dd[1] if is_bright else dd[0])

    for b in beads:
        if b.nn_um < p.isolation_um:
            b.reasons.append("neighbour")
        if not (p.brightness_range[0] <= b.relative_brightness <= p.brightness_range[1]):
            b.reasons.append("brightness")
        s = np.sqrt(b.sigma_px[1] * b.sigma_px[2])
        if abs(s / sig_med - 1) > p.width_tolerance:
            b.reasons.append("width")
        if b.ellipticity > p.max_ellipticity:
            b.reasons.append("elongated")
    # Channel agreement, lateral only (the axial position of one bead is too loose to judge it by).
    # The cut is per channel: at least shift_tolerance_um, wider where the positions are noisier
    # (a faint channel), median + 5 robust sigma of the population.
    def lateral_dev(b):
        sh = (b.channel_zyx_px - b.zyx_px) * [vz, vy, vx] - shift_med
        return np.hypot(sh[:, 1], sh[:, 2])

    pool_dev = np.array([lateral_dev(b) for b in pool])
    shift_cut = np.array([max(p.shift_tolerance_um, float(np.nanmedian(d) + 5 * _robust_sigma(d))) for d in pool_dev.T])
    for b in beads:
        if (lateral_dev(b) > shift_cut).any():
            b.reasons.append("channel-shift")

    _template_ncc(stack, beads, ref_channel, voxel_um, p)
    nccs = np.array([b.template_ncc for b in beads if not b.reasons and np.isfinite(b.template_ncc)])
    ncc_cut = min(p.min_template_ncc, float(np.median(nccs) - 4 * _robust_sigma(nccs))) if len(nccs) > 5 else p.min_template_ncc
    for b in beads:
        if np.isfinite(b.template_ncc) and b.template_ncc < ncc_cut:
            b.reasons.append("shape")

    if p.max_beads is not None:
        singles = sorted((b for b in beads if not b.reasons), key=lambda b: off_axis_um(b.zyx_px, (ny, nx), voxel_um))
        for b in singles[p.max_beads:]:
            b.reasons.append("surplus")

    return {"field_radius_um": None if np.isinf(radius) else radius, "brightness_mode": mode.tolist(), "lateral_sigma_median_px": sig_med,
            "channel_shift_median_um": shift_med.tolist(), "channel_shift_cut_um": shift_cut.tolist(),
            "ncc_cut": ncc_cut}
