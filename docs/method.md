# Method and `session.yaml`

What psfdistill does to a bead acquisition, every key `session.yaml` takes, and
what each output means. The [readme](../readme.md) says how to run it.

## The session

A session is **one objective, on one light path, on one day, all channels
measured together**: the chromatic shift between channels means something only
within one acquisition. It is a folder:

```
<session>/
  raw/                  the acquisition as the microscope wrote it, untouched
  session.yaml          drafted from the metadata, completed by hand
  psf_<channel>.tif     generated: the distilled PSF, for deconvolution
  psf_<channel>.json    generated: its fit, theory and provenance
  cross-sections.png    generated: every channel, XY / XZ / YZ
  beads.png             generated: the bead selection, to check it
  beads.xml             generated: TrackMate file, the averaged beads visible
  work/                 intermediates (standalone only); disposable
```

`raw/` and `session.yaml` are the record; everything else is rebuilt from them
and can be deleted. Any format Bio-Formats reads will do (CZI, ND2, SlideBook,
OME-TIFF, a MetaXpress plate...).

## Steps

| Step | Where | What |
| --- | --- | --- |
| export | Fiji (jgo), `fiji/export_stack.groovy` | Bio-Formats reads the series, saved as a TIFF hyperstack, with its metadata as JSON |
| select | Python, `src/psfdistill/beads.py` | detect on the z projection of the reference channel; fit every bead in every channel; keep the **single** ones |
| average | Fiji, `fiji/average_psf.groovy` | `AveragePSFFromSpotsCommand` of bigdataviewer-biop-tools: median of the kept beads, re-centred sub-pixel on their reference-channel position, in a 128³ box |
| fit | Python, `src/psfdistill/fit.py` | 1D Gaussian + offset along x, y, z through the peak, window 1.5 x FWHM (as `PSFFitReportCommand` of the same library) |

Planes whose median jumps (a saturated or dark frame) are replaced by their
neighbours before anything else.

### Bead selection

Beads of a bead slide sit in one layer, so they are detected on the z
projection of the band-passed reference channel, then located in 3D and fitted
in every channel. Every detection is kept, the faint ones included: they are
what makes a bright bead's neighbourhood crowded. A detection is averaged only
if it passes every test; `beads.png` shows the kept ones and a sample of the
rejected, each with its reason.

| Reason in `beads.png` | Rejected because | `Params` field |
| --- | --- | --- |
| `off-centre` | outside the central field: a radius of a quarter of the image width | `field_fraction` (`null`: the whole field) |
| `surplus` | beyond the 200 single beads nearest the centre | `max_beads` |
| `border`, `z-edge` | too close to the image border, or focused too close to the first or last plane | `xy_margin_um`, `z_margin_um` |
| `saturated` | a pixel at the saturation value | `saturation` (`null`: the type's maximum) |
| `missing-channel` | not seen in every channel the session measures | `min_channel_snr` |
| `neighbour` | another detection within 3 µm, unless much fainter | `isolation_um`, `neighbour_min_brightness` |
| `brightness` | outside 0.6–1.45 x the mode of the population (a doublet is x2) | `brightness_range` |
| `width` | lateral width beyond ±20 % of the population median | `width_tolerance` |
| `elongated` | 1 − minor/major lateral axis above 0.25 | `max_ellipticity` |
| `channel-shift` | its channel-to-channel offset away from the population's by more than 0.15 µm | `shift_tolerance_um` |
| `shape` | unlike the median bead (normalised cross-correlation below 0.9) | `min_template_ncc` |

Detection itself: a band-passed peak at least 8 x its noise (`detection_snr`),
band-pass at about the in-focus PSF size (`lateral_sigma_um`,
`axial_sigma_um`).

**Why the central field:** off-axis aberrations and lateral colour grow towards
the edge and would widen the median; the same fraction of the field on every
objective keeps objectives comparable; and more than 200 beads add little to
a median. A point scanner's field is small already: there `field_fraction:
null` is reasonable.

### Fit, theory and expected FWHM

The FWHM is that of a Gaussian + offset fitted to the line profile through the
peak, along each voxel axis. It is compared with two references:

- **theory** (`theory_fwhm_nm`): a point source, at the channel's emission
  wavelength λ, objective NA, immersion index n. Widefield: 0.51 λ / NA
  laterally, 0.88 λ / (n − √(n² − NA²)) axially. These are also the values of a
  confocal whose pinhole is about one Airy unit or more — a **spinning disk is
  widefield** here. Only a point scanner with a pinhole below 1 AU, or not
  given, takes the confocal ones: 0.51 / √2 λ / NA and 0.64 λ / (…).
- **expected** (`expected_fwhm_nm`): what a perfect instrument would give
  **with this measurement** — the theory, taken as a Gaussian, convolved with
  a uniformly dyed sphere of `bead_nm` and, laterally, with the raw pixel (a
  box); its FWHM computed numerically, not by adding in quadrature. The gap
  between measured and expected is the instrument's — and the mounting's: a
  bead in a medium that does not match the immersion is not accounted for.

The emission wavelength is the channel's `emission_nm` in `session.yaml` (or
the metadata), else the centre of its `emission` filter (`"525/50"` → 525).
Without NA, immersion or emission, the PSF is still measured, only not
compared.

## `session.yaml`

If it is missing, the first run drafts it from the raw metadata — never
overwriting one that exists. Standalone, the run then stops, so you check the
draft before anything is computed; in the facility mode it goes on.

### Describing the microscope (standalone)

In the facility mode the folder name and the site's registry give these;
standalone, `session.yaml` does.

```yaml
date: 2026-11-27                 # shown in titles only
microscope: Nikon Ti2 spinning disk   # titles only
objective: Plan Apo λ 60x WI     # titles only
na: 1.2                          # the theory needs it
immersion: water                 # air, water, silicone, glycerol or oil
modality: widefield              # widefield (a spinning disk included) or confocal (a point scanner)
pinhole_au: 1                    # point scanner: the pinhole in Airy units; 1 or more resolves like widefield
lines: [405, 488, 561, 640]      # optional: the excitation lines, to name the channels
```

The draft prefills `na`, `immersion` and `objective` from the metadata when the
file has them (or the objective's name: `… 100x Oil`), and `date` from the
acquisition or the file.

### The measurement

```yaml
operator: nc
beads: TetraSpeck
bead_nm: 200                 # the bead diameter: needed for the expected FWHM
mounting: 1 % agarose
temperature_c: 22
collar: 0.17                 # the correction collar, if the objective has one; `unknown` if not noted
reference_channel: '488'     # shifts are measured against it; the draft takes the one nearest 488
acquisition:                 # which raw file and series, when raw/ holds several
  file: beads-60x.nd2
  series: 0
channels:
  '488': { name: GFP, emission_nm: 517, fluor: Alexa Fluor 488, emission: "525/50" }
  '561': { name: mCherry, emission: "600/50" }
notes: ""
```

**Channel tags.** The key of each channel is its **excitation line in nm**;
`name` is the raw file's own channel name. When two channels share a line, both
take the emission filter's centre after a hyphen: `577-606` and `577-647`. The
draft takes the excitation from the metadata, snapped to the known `lines`; else
the first three-digit number in the channel name (`c488s`); else the line just
below the emission. When none of these works (NIS-Elements names a channel
`FITC` and gives only its emission), the draft keys it by its raw name, and the
run refuses it until you write the line: give `lines:` and redraft, or rename
the key by hand.

A channel left out of `channels` is ignored altogether: it neither gets a PSF
nor rejects beads (a channel binned by mistake, say).

**`z_step_um`**, the z spacing in µm, is for a raw file that gives none
(Bio-Formats reads none from a MetaXpress `.HTD` plate): the draft leaves it
empty and the run stops until it is filled. A file that gives one keeps its
own.

**`selection:`** overrides the bead-selection thresholds (`Params` in
`beads.py`, table above) for this session. Write a comment saying why beside
each one. Two cases met so far:

```yaml
selection:
  detection_snr: 40          # a crowd of faint specks would outnumber the beads
```

```yaml
selection:                   # a badly aberrated PSF: the aberration is what is measured,
  min_template_ncc: -1       # so the tests of a normal-looking bead are off
  width_tolerance: 10
  max_ellipticity: 1.0
  shift_tolerance_um: 1.0
  axial_sigma_um: 1.0        # detection band-pass at the stretched axial size: one detection per bead
  field_fraction: null       # the whole field
```

### Several acquisitions in one session

When the channels cannot all be taken in one acquisition — two dichroics too
slow to switch at every plane — `acquisitions:` lists the files, and every one
after the first **repeats the reference channel** under identical settings,
naming it with `reference:` (its raw channel name). A channel belongs to the
first acquisition unless its entry says `acquisition: 2`. Its shift is measured
against its own acquisition's copy of the reference, so every shift is against
the same configuration; the copies' FWHMs are kept in the JSON
(`reference_copy`) to show they agree. Beads are selected per acquisition
(`beads.png`, `beads_2.png`, and `.xml` alike).

```yaml
reference_channel: '488'
acquisitions:
  - file: beads-DAPI-GFP-Cy3-Cy5.nd2
    series: 0
  - file: beads-GFP-mCherry-YFP.nd2
    series: 0
    reference: GFP
channels:
  '488': { name: GFP, emission: "531/50" }
  '577-647': { name: Cy3, emission: "647/100", acquisition: 2 }
```

## Outputs

### `psf_<channel>.json`

| Field | Meaning |
| --- | --- |
| `voxel_nm` | `[x, y, z]` of the distilled PSF |
| `raw_voxel_nm` | `[x, y, z]` of the acquisition |
| `fwhm_nm` | `[x, y, z]`, Gaussian fit |
| `r2` | `[x, y, z]` of that fit |
| `theory_fwhm_nm` | `[x, y, z]`, a point source (above) |
| `expected_fwhm_nm` | `[x, y, z]`, the theory widened by bead and pixel (above) |
| `bead_nm` | the bead diameter, from `session.yaml` |
| `centre_nm` | `[x, y, z]`, offset from the box centre |
| `shift_nm` | `[x, y, z]` relative to `reference_channel`; zero for the reference |
| `beads` | number of beads averaged |
| `method`, `version` | distillation and fit, and the code's version, so a number can be traced |
| `selection` | detections, rejections by reason, the parameters used, the population's statistics |
| `fit_profiles` | the three line profiles and their fits |

### Pictures

- `cross-sections.png`: every channel, XY through the peak, then XZ and YZ
  **z-up** (towards the last plane), so a channel that focuses later sits
  higher. Pixels are square, so XZ is not squashed.
- `beads.png`: the reference channel's projection with every detection marked
  (kept, rejected and why), and XZ crops of kept and rejected beads.

## What to check

1. **`beads.png`**: are the kept beads single, isolated, in focus? If good
   beads are rejected for one reason, that test is wrong for this sample:
   relax it under `selection:`, with a comment.
2. **The number of beads** (`beads`, logged at the end of the run): a median
   of a handful of beads is noisy, and worth saying when the numbers are
   reported.
3. **Measured against expected.** For comparison: water objectives on a
   spinning disk, collars checked, gave 1.10–1.17x expected axially at
   488 nm; the same objectives with their collars unchecked gave 1.6–1.95x.
   Far more than expected axially usually means a wrong collar, an immersion
   mismatch, or something in the light path.
4. **`r2`** close to 1: a low value means the profile is not Gaussian (an
   aberrated PSF), and its FWHM is a poor summary — look at the cross-sections.
