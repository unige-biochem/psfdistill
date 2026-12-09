# CLAUDE.md

psfdistill turns a bead acquisition into distilled PSFs, their fits and
pictures. [readme.md](readme.md) says how to run it; [docs/method.md](docs/method.md)
has the method, every `session.yaml` key and every output field. Read the
method before changing a threshold or explaining a number.

## Which mode

- **Standalone** (no `psfdistill.toml`, or one without `[facility]`): `uv run
  psfdistill run FOLDER`, where FOLDER holds `raw/` and `session.yaml`. Everything
  stays local; run it freely.
- **Facility** (`psfdistill.toml` with `[facility]`, only on the UNIGE
  facility's machine): sessions live in a SharePoint library synced by
  OneDrive. **Every write there is an upload, visible to everyone**:
  `uv run psfdistill`, `run NAME`, `table`, `import` and `figures` write the
  library — run them only when the user asks. `status` is read-only.

## Helping someone measure a PSF

1. The first run drafts `session.yaml` and stops (standalone). Go through the
   draft with the user: `na`, `immersion`, `modality` (a spinning disk is
   `widefield`; a point scanner is `confocal`, with `pinhole_au` if known),
   `bead_nm`, and any channel keyed by its raw name instead of its excitation
   line. Ask for what the metadata cannot know; do not guess an NA or a bead
   size.
2. After the second run, **look at `beads.png`** (and `cross-sections.png`)
   before reporting numbers. Rejection reasons are in method.md.
3. If good beads are rejected, or bad ones kept, change **that session's**
   `selection:` in `session.yaml`, with a comment saying why — not the
   defaults in `beads.py`, which hold for every session.
4. Report the FWHM against the *expected* FWHM, with the bead count, and say
   when there are few beads or a low `r2`.

## Changing the code

- Both modes must keep working. After a change that should not alter any
  result, on the facility machine: `uv run python scripts/facility_dry_check.py`
  must list nothing, or only the viewer's `build.yaml`. It writes nothing.
- Write output files with `pipeline.write_if_changed`, never directly.
- The facility's `psf.csv` columns, folder names and files are a contract
  with the site repo (`docs/measurements.md` in sharepoint-biochem-ipa): do
  not change them without changing it.
- Keep method.md in step with `beads.py`, `fit.py` and `session.yaml` keys.

## Confidentiality

**Open** — code, scientific question and sample images may be shown to AI
tools. The facility's data folder is outside this repository, at
`I:\common\sharepoint-biochem-psf-distill`.
