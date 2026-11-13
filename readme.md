# sharepoint-biochem-psf-distill

Created by: Nicolas Chiaruttini

GitLab URL: https://gitlab.unige.ch/unige-biochem/common/sharepoint-biochem-psf-distill

Data folder (Windows):

```
I:\common\sharepoint-biochem-psf-distill
```

Data folder (macOS — Finder → Go → Connect to Server):

```
smb://isis.unige.ch/nasac/s/biochem/biochem-ipa/ipa_biochemistry/common/sharepoint-biochem-psf-distill
```

## Confidentiality

Level for this project: **open** — code, scientific question and sample images may be shown to AI tools.

This is what your PI asked for (or, if they were happy with the default, what I use unless told otherwise). It covers what may be shown to AI tools while working on the analysis.

## What it does

Turns a bead acquisition into the PSF record of the facility site: distilled PSFs per channel,
their Gaussian fits and chromatic shifts, a cross-section picture and `psf.csv`, all in the
library's `data/psf/`, and the `psf.html` viewer, a build in `builds/viewers/psf/` with its
`build.yaml`. The contract with the site (folder names, files, columns) is `docs/measurements.md`
and `docs/library.md` in
[sharepoint-biochem-ipa](https://gitlab.unige.ch/unige-biochem/common/sharepoint-biochem-ipa).

## New dataset

1. Drop the acquisition in `I:\common\sharepoint-biochem-psf-distill\`, in a folder named
   `<date>_<scope slug>_<objective tag>_<path>`, e.g.
   `2026-07-22_dudin_scope_wf-zeiss_40x-110-water_widefield`. The scope must declare the
   objective and the path in its identity block. `psfdistill` reads those from the library's
   `site/registry.json`, which the site's `publish` writes, so publish the site after adding one.
2. Run

   ```
   uv run psfdistill
   ```

   It copies new inbox files into the session's `raw/` (adds, never overwrites), processes every
   session that has no result yet or whose raw data or `session.yaml` changed, and rebuilds
   `psf.csv` and `psf.html`. Once it reports the folder's files copied, delete that folder from
   `I:` — the library's `raw/` is the only record of raw data, and `I:` is short of space.
3. If the folder holds several acquisitions, or a file several series, the run stops and asks for
   `acquisition: {file, series}` in `session.yaml`. Otherwise `session.yaml` is drafted from the
   metadata; complete it (operator, beads, collar...) and run again. Channels that needed two
   acquisitions (two dichroics) go under `acquisitions:`, each later one repeating the reference
   channel; the format is in `docs/measurements.md` of the site repo. A raw file that gives no z
   spacing (a MetaXpress `.HTD` plate) stops the run until `z_step_um` is set; the beads are then
   averaged from the exported stack, which carries it.
4. Check `beads.png` in the session folder: which beads were averaged and why the others were not.

`uv run psfdistill status` lists the sessions; `uv run psfdistill run <session>` reprocesses one.

## How

| Step | Where | What |
| --- | --- | --- |
| export | Fiji (jgo), `fiji/export_stack.groovy` | Bio-Formats reads the series, saved as a TIFF hyperstack in `work/` |
| select | Python, `src/psfdistill/beads.py` | detect on the z projection of the reference channel; fit every bead in every channel; keep the **single** ones |
| average | Fiji, `fiji/average_psf.groovy` | `AveragePSFFromSpotsCommand` of bigdataviewer-biop-tools: median of the kept beads, re-centred sub-pixel |
| fit | Python, `src/psfdistill/fit.py` | 1D Gaussian + offset along x, y, z, window 1.5 x FWHM (as `PSFFitReportCommand`) |

A bead is averaged only if it is: in the central field (within a quarter of the image width of
its centre, the same fraction on every objective) and among the 200 nearest the centre; seen in
every channel the session measures; not saturated; away from the borders and
the ends of the stack; at the brightness of a single bead (0.6-1.45 x the mode of the population,
a doublet is x2); without another bead within 3 µm; of the usual width and roundness; at the
population's channel-to-channel offset; and like the median bead. Planes whose median jumps
(a saturated or dark frame) are replaced by their neighbours first. Thresholds: `Params` in
`beads.py`.

Fiji is assembled by jgo with pinned versions (`config.py`); the launcher is vendored from the
`fiji-jgo` skill in `fiji/launcher/`. First run downloads Java and the Maven tree.
