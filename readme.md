# psfdistill

From a bead acquisition to the **distilled PSF** of every channel: the median
of the single beads, re-centred sub-pixel, as a TIFF ready for deconvolution,
with its Gaussian FWHM, the FWHM a perfect instrument would give with these
beads, the chromatic shifts between channels, and pictures to check it all.

Any microscope, any format Bio-Formats reads: widefield, spinning disk, point
scanner. Written for the imaging facility of the UNIGE Biochemistry department,
where it also keeps the PSF records of its SharePoint site (the
[facility mode](#facility-mode)), but nothing below needs that.

## Install

- [uv](https://docs.astral.sh/uv/) and git. uv brings Python and the
  dependencies.
- Internet on the first run: the Fiji steps download Java and a pinned Fiji
  (2.18.0 with bigdataviewer-biop-tools 0.24.2) through jgo, a few hundred MB,
  cached afterwards.
- Memory: Fiji gets a 12 GB heap. With less RAM, set `PSFDISTILL_FIJI_HEAP=6G`,
  or `heap` in `psfdistill.toml` (see `psfdistill.example.toml`).
- Developed and run on Windows; the code is meant to be portable, but other
  systems are untested.

```
git clone https://github.com/unige-biochem/psfdistill.git
cd psfdistill
uv run psfdistill --help
```

Run it from the clone: the Fiji scripts live beside the package, so it is not
installed as a tool.

## Use

1. **Acquire** a z-stack of sub-resolution beads (TetraSpeck 200 nm, say),
   all channels, Nyquist-sampled or finer in z, beads well spread.
2. **Make a session folder** and put the acquisition, untouched, in its `raw/`:

   ```
   2026-12-01_my-scope_60x/
     raw/
       beads-60x.nd2
   ```

3. **Run**

   ```
   uv run psfdistill run 2026-12-01_my-scope_60x
   ```

   The first run reads the metadata, drafts `session.yaml` beside `raw/`, and
   stops. **Check the draft and fill in what it leaves empty**: `na`,
   `immersion`, `modality` (`widefield`, a spinning disk included, or
   `confocal` for a point scanner), the beads (`bead_nm`), and any channel it
   could not name. [docs/method.md](docs/method.md#sessionyaml) has every key.
4. **Run again.** It ends with one line per channel:

   ```
   488: FWHM x/y/z 213/202/638 nm, expected 224/224/446, 5 beads
   ```

5. **Check `beads.png`**: which beads were averaged, and why the others were
   not. If good beads were rejected, relax that test under `selection:` in
   `session.yaml` and run again.

A run redoes everything from `raw/` and `session.yaml`; the exported stack is
cached in `work/` (delete it freely). `--force` re-exports. `uv run psfdistill
figures FOLDER` redraws `cross-sections.png` only.

## What you get

| File | What |
| --- | --- |
| `psf_<channel>.tif` | the distilled PSF, 128³ voxels of float32, at the raw voxel size, not normalised; `<channel>` is the excitation line in nm |
| `psf_<channel>.json` | FWHM, fit quality, theory and expected FWHM, shift from the reference channel, beads used, selection statistics, method and version |
| `cross-sections.png` | every channel, XY / XZ / YZ |
| `beads.png` | the bead selection |
| `beads.xml` | a TrackMate file over the raw data, the averaged beads visible |

## How it works

Fiji (Bio-Formats) exports the stack; Python detects the beads on the
reference channel, fits each in every channel and keeps the single ones —
central field, isolated, not saturated, single-bead brightness, usual width,
roundness, shape and channel offset; Fiji (bigdataviewer-biop-tools
`AveragePSFFromSpotsCommand`) takes their median, re-centred; Python fits a
Gaussian along x, y and z and compares it with the theory widened by the bead
and the pixel. The detail, the thresholds and the reasoning:
[docs/method.md](docs/method.md).

| Code | What |
| --- | --- |
| `src/psfdistill/cli.py` | the command line |
| `src/psfdistill/session.py` | a session: its folder, `session.yaml`, the draft, channel tags |
| `src/psfdistill/pipeline.py` | the steps of a run; in the facility mode, `psf.csv`, the viewer and the inbox |
| `src/psfdistill/beads.py` | detection and selection; thresholds in `Params` |
| `src/psfdistill/fit.py` | Gaussian fit, theory, expected FWHM |
| `src/psfdistill/figures.py` | `beads.png`, `cross-sections.png` |
| `fiji/*.groovy` | export and averaging; `fiji/launcher/` runs them in a jgo-assembled Fiji |

## Facility mode

At the facility, `psfdistill.toml` (not in git) has a `[facility]` table naming
the SharePoint library, synced by OneDrive, and an inbox. Then:

- a session lives in the library's `data/psf/`, named
  `<date>_<scope slug>_<objective tag>_<path>`, e.g.
  `2026-07-22_dudin_scope_wf-zeiss_40x-110-water_widefield`; the scope, its
  objectives, paths and lines come from the site's `site/registry.json` in the
  library (written by the site's `publish`), so `session.yaml` does not
  describe the microscope;
- `uv run psfdistill` copies new inbox folders into their session's `raw/`
  (adds, never overwrites), processes every session not done yet, and rebuilds
  `psf.csv` and the `psf.html` viewer (`builds/viewers/psf/`, with its
  `build.yaml`);
- `run NAME` takes a session's name (`run _extra/NAME` for a trial), `status`
  lists them, `table` rebuilds the CSV and the viewer, `import` only copies the
  inbox;
- every write is an upload, so a file is written only when its content changed.

New dataset:

1. Drop the acquisition in `I:\common\sharepoint-biochem-psf-distill\`, in a
   folder named like its session. The scope must declare the objective and the
   path in its identity block; publish the site after adding one.
2. `uv run psfdistill`. Complete the drafted `session.yaml` (operator, collar...)
   and run again. Once the folder's files are reported copied, delete it from
   `I:` — the library's `raw/` is the only record of raw data.
3. Check `beads.png` in the session folder. `push --apply` in the site repo
   refreshes the scope pages.

The contract with the site (folder names, files, `psf.csv` columns, what
appears on a page) is `docs/measurements.md` and `docs/library.md` in
[sharepoint-biochem-ipa](https://gitlab.unige.ch/unige-biochem/common/sharepoint-biochem-ipa)
(UNIGE only).

A standalone folder can still be run on the facility machine: `run` takes a
path as well as a name.

## Project

Created by Nicolas Chiaruttini, UNIGE Biochemistry imaging facility.

- GitHub: https://github.com/unige-biochem/psfdistill (until 2026-12-09 on the
  UNIGE GitLab, as `common/sharepoint-biochem-psf-distill`)
- Licence: MIT
- Data folder (the facility's inbox): `I:\common\sharepoint-biochem-psf-distill`,
  or `smb://isis.unige.ch/nasac/s/biochem/biochem-ipa/ipa_biochemistry/common/sharepoint-biochem-psf-distill`
  on macOS
- Confidentiality: **open** — code, scientific question and sample images may
  be shown to AI tools.
