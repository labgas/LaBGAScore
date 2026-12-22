# figures — validation and test runs

The evidence behind the defaults of `LaBGAScore_brain_figure`: comparisons, defects
found and how their fixes were tested, and every test run, under the headings of
[`README.md`](README.md) it supports. Usage is in the README; what not to break when
editing is in [`CLAUDE.md`](CLAUDE.md).

Every number here is a **dated measurement** on the LaBGAS server (MATLAB R2021a,
CanlabCore of 2026-11) on a named dataset: CanlabCore's `emotionreg` sample,
bitter-reward, DISCOVERIE or MoodBugs WP2. Re-derive a number before relying on it.

## Contents

- [Styles](#styles)
- [Design decisions](#design-decisions)
  - [Surface projection](#surface-projection)
  - [Surface colour range (v1.3.1)](#surface-colour-range-v131)
  - [Export: `print`, not `exportgraphics`](#export-print-not-exportgraphics)
  - [Export renderer](#export-renderer)
  - [Threshold layers](#threshold-layers)
- [Test runs](#test-runs)

---

## Styles

**`'unthresholded_outline'`, v1.3** ([README](README.md#styles)), on MoodBugs WP2
model_3 (TFCE, FWE cut-off 247.25, positive clusters only):

- **The value defines significance**: an ordinary t map thresholded at p < .001
  uncorrected (FDR q < .05 leaves no voxel) has 243 significant voxels, all with
  |t| ≥ 3.45, so one colorbar is correct.
- **A colorbar side without significant voxels is cut** (v1.3.1): the TFCE map's
  negative side reached −215 but 99% of it lay above −66, so the key now runs
  `≤−66.5` … 0 … 247, `≥276`.

The full runs are under [Test runs](#test-runs), v1.3 and v1.3.1.

---

## Design decisions

### Surface projection

Projected (MNIsurf) and unprojected fsLR surfaces rendered side by side on a
bitter-reward t-map at p < .001: the unprojected default showed a handful of blobs
where the projected rendering showed the cortical signal.

### Surface colour range (v1.3.1)

**Defect, fixed in v1.3.1 (2026-12-11).** CANlab's `addblobs` keeps an explicit
`'cmaprange'` on a layer only when the same call draws a montage; a surface-only call
recomputes the range from the data (`canlab_default_cmaprange`), so every fsLR surface
was coloured on its own scale, not the colorbar's. Found on MoodBugs TFCE: negative
values of −2 to −15 on a ±247 scale were near grey on the slices but saturated blue on
the surfaces. How the fix was tested: see [v1.3.1](#v131-2026-12-11) below.

### Export: `print`, not `exportgraphics`

`exportgraphics` crops to the content: a 183 mm figure at 200 dpi came out
1362 x 242 px instead of 1441 x 303. `print` with a fixed paper size gives the exact
width.

### Export renderer

CANlab slices are `surface` objects, for which `print` falls back to painters unless
told otherwise: 21 s against 12 s through OpenGL for one row of slices. Headless MATLAB
has no OpenGL at all (`opengl('data')` reports `None`) and uses painters.

### Threshold layers

CanlabCore does not restack blobs, and a stricter threshold layer painted over a
lenient one came out underneath it: in `emotionreg`, FDR q < .05 (2190 voxels) was
almost invisible inside p < .01 (3511). Fixed by making the layers non-overlapping.

---

## Test runs

### Initial runs (2026-11-26/27)

- **The example script, headless**, start to finish, on the final code: all 19
  figure sections, 20 files (19 png + the composite's pdf) in 440 s, no figure
  left open and no warning from the function, with checksums confirming the code did
  not change during the run. Every output was inspected; the
  [Gallery](README.md#gallery) is that run.
- **Options the example does not use**, headless on `emotionreg`: `'underlay',
  'mni152_1mm'` (slices and the `compact2` preset), `'clip_mask'` with
  `brain_mask_fmriprep20_template_1000.nii` (40 of 2190 FDR-significant voxels
  removed, 23 regions -> 22), zoom boxes given in reverse page order, and
  topography with `'hemisphere', 'left'` and with `'inset', false`, and the
  error for a `'zoom'` ROI name the atlas does not have.
- **Every layout on real bitter-reward second-level objects**, interactively,
  on 2026-11-26 - before the underlay, clip-mask, label-atlas, topography
  annotation and topography-inset changes of 2026-11-27, which were run on
  `emotionreg` only:
  `model_1_food_images` t-maps, Bayes-factor maps (2·ln BF, min BF10 = 0.23 at
  n = 21), SVM weight maps and the 21 participant contrast images, and
  `model_3_food_images`'s atlas and mask objects. These results come from the
  superseded first level and were used only to exercise the code.
- `checkcode` reports nothing on either file; `clean/use_before_def.py` passes on
  `figures/`. `clean/set_after_use.py` flags 30 names in the function file, all
  the same variable name reused in separate local functions, which a checker
  written for scripts reads as one namespace.

### v1.2 raincloud insets (2026-12-03)

Headless:

- the four existing zoom sections (11, 11b-d) are **pixel-identical** to v1.1,
  so the slice and topography insets are unchanged;
- on `emotionreg`, matrix input reproduces image input exactly, and every inset
  equals an independently extracted cluster mean;
- on DISCOVERIE model_2h (158 subjects, HC/IBS), the four "stronger activation in
  IBS" clusters, drawn from a region array with the z-scored contrast images,
  match `LaBGAScore_secondlevel_extract_direction`'s extracted values to
  5e-15. The vmPFC inset shows HC -0.886 against IBS -0.256: less
  deactivation, not more activation;
- a box with image data raises `insetBox`, as intended;
- the region-array input fix in `resolve_colour` was found by this run;
- the example script again on v1.2: all 20 figure sections, 21 files, no error and
  no warning from the function.

### v1.3 outline style (2026-12-05/11)

Headless, on MoodBugs WP2 model_3 (TFCE, FWE cut-off 247.25, positive clusters only):

- the TFCE map with `'sig_threshold'`: one bar, −215 … 0 … 247, `≥276`;
- the signed t map masked by TFCE significance, without
  `'sig_threshold'`: the two-bar key (non-significant |t| reaches 4.73,
  the weakest significant voxel 0.89), positive arm only;
- the same t map thresholded at p < .001 uncorrected (FDR q < .05 leaves
  no voxel), as `'unthresholded_outline'` (one bar, ±3.45, both arms) and
  as plain blobs (unchanged CANlab look);
- the example script: all 21 files, no error. Against the gallery, section
  4 changed (the new outline defaults) and 16 on its surfaces only (no
  slice-panel layers painted onto them any more); 11d differs by a
  sub-pixel offset of the whole figure from its separate 2026-11-30
  downscale, and the other 17 are pixel-identical;
- raincloud y labels keep a parenthesised part whole ('superior premotor R' /
  '(pre - post)' instead of '... R (pre -' / 'post)'), checked on MoodBugs
  Fig 5b; the example's 11e labels are unchanged.

### v1.3.1 (2026-12-11)

Headless, testing the [surface colour range](#surface-colour-range-v131) fix: on
MoodBugs WP2 model_3 Fig 5, a test map with every negative voxel set to −10 rendered
near grey on the slices and saturated blue on the surfaces before the fix, near grey on
both after; the real TFCE figure changed on its surfaces only (2.8% of pixels), panel b
(no surfaces) not at all. The negative key side is now `≤−66.5` (99th percentile)
instead of −215, and on the TFCE-masked t map `≤−2.28` instead of mirroring +2.83. The
example script: all 21 files, no error; sections 7, 8 (MNI surfaces without a montage,
the cutaway) and 16 changed on their surfaces only - less saturated, now on the
colorbar's scale - and the other 17 are pixel-identical to the previous run.

Not tested: see [Known limitations](README.md#known-limitations).
