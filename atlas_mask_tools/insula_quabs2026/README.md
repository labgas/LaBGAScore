# insula_quabs2026 — the four functional insula regions of Quabs et al. (Nature 2026)

The insula parcellation of Quabs et al., *Functional architecture of the human insula*,
Nature 660, 158–167 (2026), <https://doi.org/10.1038/s41586-026-11175-2>, as CANlab atlas
objects, label images and an interactive viewer, plus a function that tells you how any
image, ROI set or atlas maps onto it. **No mask data are stored in this repository**: the
authors' data repository has no license (one was requested on 2026-12-22), so
`LaBGAScore_atlas_insula_quabs2026.m` downloads the masks at a fixed commit and checks them
against their SHA-256 hashes.

---

## Contents

- [The four regions](#the-four-regions)
- [Files](#files)
- [Getting the atlas](#getting-the-atlas)
- [Using it](#using-it)
  - [As an ROI set or mask](#as-an-roi-set-or-mask)
  - [Overlap of your own images, ROIs or atlases](#overlap-of-your-own-images-rois-or-atlases)
  - [The viewer](#the-viewer)
- [How canlab2024 maps onto the four regions](#how-canlab2024-maps-onto-the-four-regions)
- [Space and resolution](#space-and-resolution)
- [License, citation and credits](#license-citation-and-credits)
- [Dependencies](#dependencies)

---

## The four regions

k-means clusters of the Julich-Brain insula areas by the responses that intracranial
electrical stimulation evoked there (87 epilepsy patients with SEEG; Fig. 1 of the paper):

| region | position | Julich-Brain areas | profile |
|---|---|---|---|
| **I** | dorsal–posterior | Ig1–3, Id2 (+ Id4, reassigned) | pain and temperature; somatotopic somatosensation |
| **II** | ventral–posterior | Id3, Id5, Ia1, Ia2 | somatosensation across several body parts |
| **III** | mid-anterior | Id6, Id9 | visceral sensations; anxiety |
| **IV** | anterior–polar | Id7, Id8, Id10 | silent to stimulation; salience detection; strongest outflow to I–III and to prefrontal and anterior cingulate cortex |

The paper numbers them I–IV; the repository files are `region_1`…`region_4`, which are I…IV
in that order ([checked](../VALIDATION.md#insula_quabs2026)). Volumes (1 mm): 2,838–3,618 mm³ per region and
hemisphere, 25,662 mm³ in all.

## Files

```
LaBGAScore_atlas_insula_quabs2026.m                   download, verify, build everything (run once)
LaBGAScore_insula_quabs2026_overlap.m                 overlap of any image / CANlab object with the regions
LaBGAScore_insula_quabs2026_viewer.m                  the viewer page, with your images preloaded
LaBGAScore_atlas_insula_quabs2026_vs_canlab2024.m     reproduces the canlab2024 tables below
insula_quabs2026_viewer_template.html                 the viewer without data (36 KB)
downloaded/                                           outputs; gitignored, created by the script
```

`downloaded/` after the build script has run:

| file | what |
|---|---|
| `insula_quabs2026_atlas_object.mat` | `atlas_obj`, 1 mm, 8 parcels |
| `insula_quabs2026_2mm_atlas_object.mat` | `atlas_obj`, 2 mm analysis grid |
| `insula_quabs2026_labels_1mm.nii`, `..._labels_2mm.nii` | label images, 1–4 = I–IV left, 5–8 = I–IV right |
| `insula_quabs2026_viewer.html` | the viewer (4.9 MB, self-contained, works offline) |
| `insula_quabs2026_viewer_data.js` | the viewer's embedded images, reused by the functions |
| `insula_quabs2026_vs_canlab2024.md` | the tables below |
| `source/` | the downloaded files, unchanged |

## Getting the atlas

```matlab
LaBGAScore_atlas_insula_quabs2026      % ~20 s; rerunning skips files already downloaded and verified
```

By default everything goes to `downloaded/` next to the script, so on the lab server one
run serves every user of the shared LaBGAScore clone. Set `outdir` at the top of the script
for your own copy. The script stops if a file does not match its hash, if a mask is not on
the expected grid, if two regions overlap, or if a voxel count differs from the published
files.

## Using it

### As an ROI set or mask

```matlab
load(fullfile(atlas_dir, 'insula_quabs2026_2mm_atlas_object.mat'))   % atlas_obj
atlas_obj.labels      % Ins_I_dorsal_posterior_L ... Ins_IV_anterior_polar_R
atlas_obj.labels_2    % Ins_I_L ... Ins_IV_R
atlas_obj.labels_3    % Ins_posterior_L/_R (I+II), Ins_anterior_L/_R (III+IV)
atlas_obj.labels_4    % Ins_L / Ins_R
```

The parcels are binary and do not overlap, so ROI means extracted from them are never
mislabelled by the `'noreplace'` merge in `prep_3a` (cf. [Overlapping ROIs](../README.md#overlapping-rois)).
To use them as an ROI set in `prep_3a`, save them in the shape `LaBGAScore_atlas_rois_from_atlas.m`
writes, or merge them into one built with that script.

> **Substring matching.** `select_atlas_subset` matches substrings, so `'Ins_I'` also
> selects `Ins_II`, `Ins_III` and `Ins_IV`. Select with the full label
> (`'Ins_I_dorsal_posterior_L'`) or pass `'exact'`.

Use the 2 mm object for second-level analyses (data resampled to 2 mm) and the 1 mm
object for anything at 1 mm. The 2 mm parcels are 2–6% larger than the 1 mm ones and agree
with them at Dice 0.87–0.89 (see [Space and resolution](#space-and-resolution)).

### Overlap of your own images, ROIs or atlases

```matlab
T = LaBGAScore_insula_quabs2026_overlap(obj);
```

`obj` is a `.nii`/`.nii.gz` path, an `fmri_data`, `fmri_mask_image` or `statistic_image`
object (nonzero voxels; a thresholded `statistic_image` counts only its significant voxels),
an `atlas` object (one unit per parcel, or per distinct name at `'level', 'labels_3'` etc.)
or a `region` array (one unit per region). For each unit `T` gives its volume, the share of
it inside each of the eight regions (`pct_I_L` …), the share of each region it covers
(`cover_I_L` …) and the best Dice. Options write the same as markdown tables
(`'markdown', file`) and as a viewer page with one overlay per unit (`'viewer', file`):

```matlab
T = LaBGAScore_insula_quabs2026_overlap(threshold(t, .05, 'fdr'), 'name', 'pain > rest');
T = LaBGAScore_insula_quabs2026_overlap(roi_atlas, 'viewer', 'my_rois_vs_insula.html');
T = LaBGAScore_insula_quabs2026_overlap(load_atlas('canlab2024_fine_2mm'), 'level', 'labels_3');
```

Volumes are counted in the input's own space; the overlap samples the input by nearest
neighbour at the regions' 1 mm voxels, so nothing is interpolated.

### The viewer

`downloaded/insula_quabs2026_viewer.html` opens in any browser with WebGL2, offline. It shows
the regions filled or outlined on the MNI152 2009c template in slices and 3D, reads out the
region under the crosshair, and accepts `.nii`/`.nii.gz` files dropped on it (MNI space, any
voxel size; read in the browser, never uploaded). For each map it tables how much falls in
each region and how much of each region it covers.

To open it with your own images or CANlab objects already loaded:

```matlab
LaBGAScore_insula_quabs2026_viewer({t, roi_atlas, 'my_roi.nii'}, 'names', {'t FDR', 'ROIs', 'my ROI'}, ...
    'fname', fullfile(resultsdir, 'insula_viewer.html'));
```

For a general result viewer with these regions named under the crosshair, CanlabCore's
`canlab_niivue` takes the atlas object directly: `canlab_niivue(t, 'atlas', atlas_obj)`.
This page and `canlab_niivue` share NiiVue: the template stores no copy of it, and the
functions inline CanlabCore's pinned build (`canlab_niivue/assets/niivue.js`, 0.57.0) when
they write a page.

## How canlab2024 maps onto the four regions

How the insula parcels of `canlab2024_fine_2mm` overlap the four regions, at the atlas's
three label levels: `labels_4` (coarsest), `labels_3`, and `labels_2` (Glasser parcels; the
same as `.labels` in canlab2024). Generated by
`LaBGAScore_atlas_insula_quabs2026_vs_canlab2024.m` (2026-12-22). Atlas parcels are taken at
their stored index (maximum-probability labels).

**In short: no canlab2024 parcel or group stands in for a Quabs region** (best Dice 0.30–0.52
at every level).

- **Front–back.** canlab2024's anterior–posterior boundary lies further back than Quabs's:
  region III is 24–31% `insula_posterior` (Ctx_PoI2).
- **The second split.** The Quabs regions split dorsal–ventral in the back (I vs II) and mid
  vs pole in the front (III vs IV). canlab2024 splits by cytoarchitecture (granular,
  dysgranular, agranular), and neither cut lines up with it.
- **Region IV** reaches beyond the insula into the posterior orbitofrontal cortex and frontal
  operculum: 18–23% of it is Ctx_47s (`BA47`, `cingulate_ventral_frontal`).
- **Closest matches:** region III ≈ Ctx_MI (+ PoI2); region IV ≈ Ctx_AAIC + AVI (+ 47s);
  region II ≈ `inferior_dysgranular_insula` (77–83% of it); region I is split between
  `posterior_granular_insula` and `inferior_dysgranular_insula`.
- **canlab2024's insula groups are larger**: 37–60% of `insula_anterior`/`insula_posterior`
  lies outside the four regions (operculum and deeper voxels).

For ROI analyses grounded in the paper, use the Quabs regions themselves.

### `labels_4` (coarsest)

**Units at level `labels_4` → Quabs regions.** Units with ≥ 5% of their volume in, or covering ≥ 5% of, a Quabs region. Percent of the unit's volume; left and right regions summed (units are lateralised, so one side carries it).

| unit | mm³ | outside | I | II | III | IV | best Dice |
|---|---:|---:|---:|---:|---:|---:|---|
| `auditory_early_L` | 9,672 | 98% | 2% | 0% | 0% | 0% | 0.03 (I L) |
| `auditory_early_R` | 7,864 | 97% | 3% | 0% | 0% | 0% | 0.04 (I R) |
| `cingulate_ventral_frontal_L` | 61,800 | 99% | 0% | 0% | 0% | 1% | 0.02 (IV L) |
| `cingulate_ventral_frontal_R` | 57,896 | 99% | 0% | 0% | 0% | 1% | 0.02 (IV R) |
| `insula_anterior_L` | 9,856 | 54% | 1% | 1% | 19% | 25% | 0.37 (IV L) |
| `insula_anterior_R` | 10,936 | 60% | 0% | 2% | 19% | 20% | 0.30 (IV R) |
| `insula_operculum_L` | 8,488 | 86% | 4% | 0% | 7% | 2% | 0.10 (III L) |
| `insula_operculum_R` | 6,920 | 83% | 3% | 0% | 9% | 5% | 0.12 (III R) |
| `insula_posterior_L` | 9,424 | 37% | 23% | 28% | 12% | 0% | 0.43 (II L) |
| `insula_posterior_R` | 9,448 | 37% | 24% | 30% | 9% | 0% | 0.45 (II R) |

**Quabs regions → units at level `labels_4`.** Share of each region made up by each unit (≥ 5%).

| region | mm³ | made up of |
|---|---:|---|
| I L | 2,953 | `insula_posterior_L` 74%, `insula_operculum_L` 12%, `auditory_early_L` 7%; not in any unit 0% |
| II L | 2,987 | `insula_posterior_L` 90%; not in any unit 0% |
| III L | 3,618 | `insula_anterior_L` 51%, `insula_posterior_L` 31%, `insula_operculum_L` 17%; not in any unit 0% |
| IV L | 3,326 | `insula_anterior_L` 73%, `cingulate_ventral_frontal_L` 20%, `insula_operculum_L` 6%; not in any unit 0% |
| I R | 2,838 | `insula_posterior_R` 81%, `auditory_early_R` 8%, `insula_operculum_R` 8%; not in any unit 0% |
| II R | 3,162 | `insula_posterior_R` 90%, `insula_anterior_R` 7%; not in any unit 0% |
| III R | 3,557 | `insula_anterior_R` 58%, `insula_posterior_R` 24%, `insula_operculum_R` 18%; not in any unit 0% |
| IV R | 3,221 | `insula_anterior_R` 66%, `cingulate_ventral_frontal_R` 23%, `insula_operculum_R` 10%; not in any unit 0% |

### `labels_3`

**Units at level `labels_3` → Quabs regions.** Units with ≥ 5% of their volume in, or covering ≥ 5% of, a Quabs region. Percent of the unit's volume; left and right regions summed (units are lateralised, so one side carries it).

| unit | mm³ | outside | I | II | III | IV | best Dice |
|---|---:|---:|---:|---:|---:|---:|---|
| `BA47_L` | 17,320 | 96% | 0% | 0% | 0% | 4% | 0.06 (IV L) |
| `BA47_R` | 17,568 | 96% | 0% | 0% | 0% | 4% | 0.07 (IV R) |
| `PIR_R` | 3,864 | 93% | 0% | 5% | 1% | 1% | 0.06 (II R) |
| `anterior_agranular_insula_L` | 7,328 | 41% | 2% | 0% | 25% | 32% | 0.44 (IV L) |
| `anterior_agranular_insula_R` | 7,072 | 41% | 0% | 0% | 29% | 30% | 0.41 (IV R) |
| `anterior_operculum_L` | 6,128 | 92% | 0% | 0% | 5% | 3% | 0.07 (III L) |
| `anterior_operculum_R` | 4,992 | 88% | 0% | 0% | 5% | 7% | 0.08 (IV R) |
| `auditory+_L` | 8,224 | 98% | 2% | 0% | 0% | 0% | 0.03 (I L) |
| `auditory+_R` | 6,976 | 97% | 3% | 0% | 0% | 0% | 0.04 (I R) |
| `inferior_dysgranular_insula_L` | 6,656 | 31% | 18% | 35% | 17% | 0% | 0.48 (II L) |
| `inferior_dysgranular_insula_R` | 7,216 | 36% | 16% | 36% | 12% | 0% | 0.50 (II R) |
| `posterior_granular_insula_L` | 2,768 | 51% | 36% | 14% | 0% | 0% | 0.34 (I L) |
| `posterior_granular_insula_R` | 2,232 | 38% | 51% | 11% | 0% | 0% | 0.45 (I R) |
| `posterior_operculum_L` | 2,360 | 73% | 15% | 0% | 12% | 0% | 0.13 (I L) |
| `posterior_operculum_R` | 1,928 | 70% | 11% | 0% | 19% | 0% | 0.14 (III R) |

**Quabs regions → units at level `labels_3`.** Share of each region made up by each unit (≥ 5%).

| region | mm³ | made up of |
|---|---:|---|
| I L | 2,953 | `inferior_dysgranular_insula_L` 41%, `posterior_granular_insula_L` 33%, `posterior_operculum_L` 12%, `auditory+_L` 5%; not in any unit 0% |
| II L | 2,987 | `inferior_dysgranular_insula_L` 77%, `posterior_granular_insula_L` 13%; not in any unit 0% |
| III L | 3,618 | `anterior_agranular_insula_L` 51%, `inferior_dysgranular_insula_L` 31%, `anterior_operculum_L` 9%, `posterior_operculum_L` 8%; not in any unit 0% |
| IV L | 3,326 | `anterior_agranular_insula_L` 71%, `BA47_L` 19%, `anterior_operculum_L` 6%; not in any unit 0% |
| I R | 2,838 | `inferior_dysgranular_insula_R` 40%, `posterior_granular_insula_R` 40%, `auditory+_R` 8%, `posterior_operculum_R` 8%; not in any unit 0% |
| II R | 3,162 | `inferior_dysgranular_insula_R` 83%, `posterior_granular_insula_R` 8%, `PIR_R` 7%; not in any unit 0% |
| III R | 3,557 | `anterior_agranular_insula_R` 57%, `inferior_dysgranular_insula_R` 24%, `posterior_operculum_R` 10%, `anterior_operculum_R` 7%; not in any unit 0% |
| IV R | 3,221 | `anterior_agranular_insula_R` 66%, `BA47_R` 22%, `anterior_operculum_R` 10%; not in any unit 0% |

### `labels_2` (finest, Glasser)

**Units at level `labels_2` → Quabs regions.** Units with ≥ 5% of their volume in, or covering ≥ 5% of, a Quabs region. Percent of the unit's volume; left and right regions summed (units are lateralised, so one side carries it).

| unit | mm³ | outside | I | II | III | IV | best Dice |
|---|---:|---:|---:|---:|---:|---:|---|
| `Ctx_47s_L` | 4,056 | 85% | 0% | 0% | 0% | 15% | 0.16 (IV L) |
| `Ctx_47s_R` | 4,136 | 83% | 0% | 0% | 0% | 17% | 0.19 (IV R) |
| `Ctx_52_L` | 1,152 | 40% | 27% | 33% | 0% | 0% | 0.18 (II L) |
| `Ctx_52_R` | 800 | 44% | 27% | 29% | 0% | 0% | 0.12 (I R) |
| `Ctx_AAIC_L` | 1,824 | 39% | 0% | 0% | 5% | 56% | 0.40 (IV L) |
| `Ctx_AAIC_R` | 2,192 | 39% | 0% | 0% | 19% | 42% | 0.34 (IV R) |
| `Ctx_AVI_L` | 2,432 | 61% | 0% | 0% | 1% | 38% | 0.32 (IV L) |
| `Ctx_AVI_R` | 2,752 | 56% | 0% | 0% | 5% | 39% | 0.36 (IV R) |
| `Ctx_FOP2_L` | 1,064 | 90% | 10% | 0% | 0% | 0% | 0.05 (I L) |
| `Ctx_FOP2_R` | 1,056 | 82% | 18% | 0% | 0% | 0% | 0.10 (I R) |
| `Ctx_FOP3_L` | 1,296 | 59% | 19% | 0% | 22% | 0% | 0.12 (I L) |
| `Ctx_FOP3_R` | 872 | 55% | 3% | 0% | 42% | 0% | 0.17 (III R) |
| `Ctx_FOP4_L` | 3,752 | 90% | 0% | 0% | 8% | 2% | 0.09 (III L) |
| `Ctx_FOP4_R` | 2,296 | 86% | 0% | 0% | 11% | 3% | 0.08 (III R) |
| `Ctx_FOP5_L` | 2,376 | 95% | 0% | 0% | 0% | 5% | 0.04 (IV L) |
| `Ctx_FOP5_R` | 2,696 | 90% | 0% | 0% | 0% | 9% | 0.09 (IV R) |
| `Ctx_Ig_L` | 1,616 | 58% | 42% | 0% | 0% | 0% | 0.30 (I L) |
| `Ctx_Ig_R` | 1,432 | 35% | 65% | 1% | 0% | 0% | 0.43 (I R) |
| `Ctx_MBelt_L` | 1,872 | 91% | 8% | 1% | 0% | 0% | 0.06 (I L) |
| `Ctx_MBelt_R` | 1,440 | 94% | 6% | 0% | 0% | 0% | 0.04 (I R) |
| `Ctx_MI_L` | 3,072 | 27% | 4% | 0% | 56% | 13% | 0.51 (III L) |
| `Ctx_MI_R` | 2,128 | 24% | 1% | 0% | 69% | 6% | 0.52 (III R) |
| `Ctx_PI_L` | 1,400 | 64% | 0% | 36% | 0% | 0% | 0.23 (II L) |
| `Ctx_PI_R` | 1,528 | 82% | 0% | 18% | 0% | 0% | 0.12 (II R) |
| `Ctx_Pir_R` | 3,864 | 93% | 0% | 5% | 1% | 1% | 0.06 (II R) |
| `Ctx_PoI1_L` | 1,960 | 23% | 32% | 45% | 0% | 0% | 0.35 (II L) |
| `Ctx_PoI1_R` | 2,048 | 25% | 22% | 52% | 0% | 0% | 0.41 (II R) |
| `Ctx_PoI2_L` | 3,296 | 21% | 17% | 28% | 34% | 0% | 0.32 (III L) |
| `Ctx_PoI2_R` | 3,640 | 23% | 19% | 35% | 23% | 0% | 0.37 (II R) |
| `Ctx_RI_R` | 2,056 | 94% | 6% | 0% | 0% | 0% | 0.05 (I R) |

**Quabs regions → units at level `labels_2`.** Share of each region made up by each unit (≥ 5%).

| region | mm³ | made up of |
|---|---:|---|
| I L | 2,953 | `Ctx_Ig_L` 23%, `Ctx_PoI1_L` 21%, `Ctx_PoI2_L` 19%, `Ctx_52_L` 10%, `Ctx_FOP3_L` 8%; not in any unit 0% |
| II L | 2,987 | `Ctx_PoI2_L` 31%, `Ctx_PoI1_L` 29%, `Ctx_PI_L` 17%, `Ctx_52_L` 13%; not in any unit 0% |
| III L | 3,618 | `Ctx_MI_L` 47%, `Ctx_PoI2_L` 31%, `Ctx_FOP4_L` 9%, `Ctx_FOP3_L` 8%; not in any unit 0% |
| IV L | 3,326 | `Ctx_AAIC_L` 31%, `Ctx_AVI_L` 28%, `Ctx_47s_L` 18%, `Ctx_MI_L` 12%; not in any unit 0% |
| I R | 2,838 | `Ctx_Ig_R` 33%, `Ctx_PoI2_R` 24%, `Ctx_PoI1_R` 16%, `Ctx_52_R` 8%, `Ctx_FOP2_R` 7%; not in any unit 0% |
| II R | 3,162 | `Ctx_PoI2_R` 40%, `Ctx_PoI1_R` 34%, `Ctx_PI_R` 9%, `Ctx_52_R` 7%, `Ctx_Pir_R` 7%; not in any unit 0% |
| III R | 3,557 | `Ctx_MI_R` 41%, `Ctx_PoI2_R` 24%, `Ctx_AAIC_R` 12%, `Ctx_FOP3_R` 10%, `Ctx_FOP4_R` 7%; not in any unit 0% |
| IV R | 3,221 | `Ctx_AVI_R` 33%, `Ctx_AAIC_R` 29%, `Ctx_47s_R` 22%, `Ctx_FOP5_R` 8%; not in any unit 0% |

## Space and resolution

**Space.** MNI152 2009c nonlinear asymmetric, the space of fMRIPrep's `MNI152NLin2009cAsym`
output, on exactly the grid of this folder's bundled 1 mm masks (193×229×193, origin
−96, −132, −78).

**2 mm.** The 2 mm label image is on the grid of the bundled 2 mm GM masks and fMRIPrep's
`res-02` output (97×115×97, origin −96.5, −132.5, −78.5). That grid is offset by half a 1 mm
voxel, so each 2 mm voxel holds exactly eight 1 mm voxels; it takes the region that holds at
least four of them. No interpolation.

**Other MNI templates.** Images in MNI152 6th generation (FSL, SPM, `MNI152NLin6Asym`) can
differ by a few mm near the insula: read overlaps near region borders with care.

## License, citation and credits

- **Masks:** Quabs J et al. Functional architecture of the human insula. *Nature* 660, 158–167 (2026). Data at
  <https://github.com/lbcn-stanford/Nature2026>, used at commit `6072003`. The repository
  has **no license**: LaBGAScore does not redistribute the files, and results using them
  should cite the paper. A license was requested on 2026-12-22.
- **Template:** MNI ICBM 152 2009c nonlinear asymmetric (Fonov et al., NeuroImage 2011),
  © McConnell Brain Imaging Centre, MNI, McGill University; downloaded from the same
  repository.
- **Viewer:** Lixin Qiu (LaBGAS), with Claude; adapted for LaBGAScore by Lukas Van
  Oudenhove, with Claude. Rendering: NiiVue (BSD-2-Clause), inlined from CanlabCore.
- **Code:** GPL-3, as the rest of LaBGAScore.

## Dependencies

- **CanlabCore** (`atlas`, `region`, `fmri_data`), with `Visualization_functions/canlab_niivue`
  (added 2026-06) for the viewer pages.
- **Neuroimaging_Pattern_Masks** only for the canlab2024 comparison.
- **SPM12** for image I/O; MATLAB R2017a or later.
- Internet access to `raw.githubusercontent.com` for the one-time download.
