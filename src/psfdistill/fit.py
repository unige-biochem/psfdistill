"""Gaussian fit of a distilled PSF, and its theoretical size.

Same method as bigdataviewer-biop-tools' PSFFitReportCommand, so that numbers can be compared with
the reports made with it: the peak is the maximum of a 3x3x3 box mean; one line profile per voxel
axis goes through it; each is fitted with A exp(-(x - mu)^2 / 2 sigma^2) + B on a window of
`window` x the half-maximum width, then refitted on a window recentred on the fitted mu. Positions
are against the box centre at pixel `dimension / 2`, the convention of AveragePSFFromSpotsCommand.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import curve_fit

FWHM_PER_SIGMA = 2 * np.sqrt(2 * np.log(2))

IMMERSION_INDEX = {"air": 1.0, "water": 1.333, "silicone": 1.406, "glycerol": 1.47, "oil": 1.518}


def _gauss(x, a, mu, sigma, b):
    return a * np.exp(-0.5 * ((x - mu) / sigma) ** 2) + b


def _half_max_width(profile: np.ndarray, i0: int) -> float:
    """Non-parametric full width at half maximum around index i0, in pixels."""
    base = float(np.min(profile))
    half = base + (profile[i0] - base) / 2
    lo = i0
    while lo > 0 and profile[lo] > half:
        lo -= 1
    hi = i0
    while hi < len(profile) - 1 and profile[hi] > half:
        hi += 1
    return max(float(hi - lo), 2.0)


def _fit_profile(profile: np.ndarray, i0: int, window: float):
    x = np.arange(len(profile), dtype=float)
    centre, width = float(i0), _half_max_width(profile, i0)
    p = None
    for _ in range(2):
        half = max(window * width, 3.0)
        sel = (x >= centre - half) & (x <= centre + half)
        xs, ys = x[sel], profile[sel]
        guess = p if p is not None else [ys.max() - ys.min(), centre, width / FWHM_PER_SIGMA, ys.min()]
        p, _ = curve_fit(_gauss, xs, ys, p0=guess, maxfev=10000)
        p[2] = abs(p[2])
        centre, width = p[1], p[2] * FWHM_PER_SIGMA
    resid = ys - _gauss(xs, *p)
    r2 = 1 - (resid ** 2).sum() / ((ys - ys.mean()) ** 2).sum()
    return p, float(r2), (xs, ys)


def fit_psf(psf: np.ndarray, voxel_nm, window: float = 1.5) -> dict:
    """psf is (z, y, x); voxel_nm is [x, y, z]. Returns fwhm, r2 and centre, each as [x, y, z]."""
    smooth = ndi.uniform_filter(psf.astype(np.float64), 3)
    pz, py, px = np.unravel_index(np.argmax(smooth), psf.shape)
    profiles = {"x": psf[pz, py, :], "y": psf[pz, :, px], "z": psf[:, py, px]}
    peaks = {"x": px, "y": py, "z": pz}
    dims = {"x": psf.shape[2], "y": psf.shape[1], "z": psf.shape[0]}
    out = {"fwhm_nm": [], "r2": [], "centre_nm": [], "profiles": {}}
    for k, v in zip("xyz", voxel_nm):
        p, r2, (xs, ys) = _fit_profile(profiles[k].astype(np.float64), peaks[k], window)
        out["fwhm_nm"].append(float(p[2] * FWHM_PER_SIGMA * v))
        out["r2"].append(r2)
        out["centre_nm"].append(float((p[1] - dims[k] / 2) * v))
        out["profiles"][k] = {"params": p.tolist(), "fit_range": [float(xs[0]), float(xs[-1])]}
    out["peak_index_zyx"] = [int(pz), int(py), int(px)]
    return out


def theory_fwhm_nm(na: float, emission_nm: float, immersion: str, modality: str = "widefield") -> list[float]:
    """Diffraction-limited FWHM [x, y, z] of a point source, bead size not included.

    0.51 lambda / NA laterally and 0.88 lambda / (n - sqrt(n^2 - NA^2)) axially, with the emission
    wavelength: the widefield values, which are also those of a confocal with a pinhole of about one
    Airy unit or more - a spinning disk, typically. Only modality "confocal" (a point scanner with a
    pinhole well below one Airy unit) takes 0.51 / sqrt(2) laterally and 0.64 lambda / (...) axially.
    """
    n = IMMERSION_INDEX[immersion]
    axial_denominator = n - np.sqrt(n ** 2 - na ** 2)
    if modality != "confocal":
        lat, ax = 0.51 * emission_nm / na, 0.88 * emission_nm / axial_denominator
    else:
        lat, ax = 0.51 / np.sqrt(2) * emission_nm / na, 0.64 * emission_nm / axial_denominator
    return [float(lat), float(lat), float(ax)]
