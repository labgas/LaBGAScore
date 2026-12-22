# atlas_mask_tools — how the mask conventions were established, and defect history

The evidence behind [`README.md`](README.md): how the naming conventions of the bundled
masks were verified by measurement, and what the scripts did before the fixes in
`LaBGAScore_atlas_binary_mask_from_atlas.m` v3.3 and `LaBGAScore_atlas_rois_from_atlas.m`
v1.6/v1.7. Counts are measurements on the files in this folder; re-measure them if a file
changes. How to use the scripts and masks is in the README.

## The scripts

### Granularity levels

**Empty levels before v3.3 / v1.6.** Emptying a level (`labelsN = {}`) did not work, and
the error pointed away from the cause:

```
Error using atlas/threshold
Empty or invalid .probability_maps. Cannot threshold
```

`select_atlas_subset` loops over the strings it is given, so `{}` matches nothing and
hands back a 0-region atlas, which `threshold` then rejects. A per-block `isempty` guard
would not have been enough on its own: the merge seeded unconditionally from the first
level, so a mask whose *first* level is the empty one failed a second way.

**Labels at the wrong level.** The real case behind `strict_labels`:
`insula_anterior_L` and `insula_operculum_L` exist in `canlab2024_fine_2mm` only at
`labels_4`, so requesting them at `labels_3` contributed no parcels at all, and before
v3.3 did so in silence.

### Overlapping ROIs

**Mislabelled ROI means before v1.7.** `prep_3a` merges the flat ROIs with
`'noreplace'`, so a voxel shared by two ROIs was kept only by the first. An ROI nested in
an earlier one lost all its voxels, and `apply_parcellation` then renumbered the remaining
labels, so **every later ROI mean was saved under the wrong name** and the last columns
were `NaN`. In bitter-reward model_3, `mINS` (`Ctx_MI`) was nested in `aINS`: the columns
named `mINS` held pACC, and the pACC columns were empty.

## The bundled masks

### Gray-matter masks

The trailing number is the GM probability threshold × 100 applied to the bundled
`tpl-MNI152NLin2009cAsym_res-01_label-GM_probseg.nii`. Verified: the voxel count of each
mask matches thresholding that probseg at the stated value, exactly, at every threshold.

### Brain masks

How the T1w-intensity reading of the trailing number was established, since the names do
not say it:

- `_0` is **byte-for-byte identical** to templateflow's
  `tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask` — same 1,886,574 voxels, zero
  differing. So `_0` means "no intensity threshold applied".
- `_1000` is **exactly** `_0 ∩ (T1w ≥ 1000)`; the minimum T1w value inside it is
  precisely 1000.
- `_1800` matches `_0 ∩ (T1w ≥ 1800)` to within **2 voxels out of 1.88 million** (its
  minimum interior T1w value is 1799), so 1800 is plainly the intended threshold and the
  residual is rounding.
- All three are strictly nested: `_1800` ⊂ `_1000` ⊂ `_0`.

## insula_quabs2026

Checks behind [`insula_quabs2026/README.md`](insula_quabs2026/README.md), 2026-12-22, on the
files of `github.com/lbcn-stanford/Nature2026` at commit `6072003`. The build script repeats
the hash, grid, value and volume checks on every run and stops if one fails.

- **Hashes.** SHA-256 of the eight `region_*.nii.gz` and of `mni_icbm152_t1_tal_nlin_asym_09c.nii`
  are pinned in `LaBGAScore_atlas_insula_quabs2026.m`.
- **Grid.** All eight masks and the template are on exactly the grid of
  `brain_masks/brain_mask_fmriprep20_template_0.nii` (193×229×193, 1 mm, origin −96, −132, −78).
  The masks carry only a qform (sform code 0), which SPM reads.
- **Values.** Each mask holds 0 and its region number; no voxel is in two masks; left masks
  have no voxel at x > 0 and right masks none at x < 0.
- **Volumes and centroids** (1 mm³ voxels; centroid in MNI mm):

| region | left mm³ | left centroid | right mm³ | right centroid | 2 mm voxels L / R | Dice 2 mm vs 1 mm L / R |
|---|---:|---|---:|---|---|---|
| I | 2,953 | −37.7, −12.9, 8.9 | 2,838 | 37.6, −11.2, 9.1 | 389 / 372 | 0.875 / 0.865 |
| II | 2,987 | −39.9, −7.1, −6.6 | 3,162 | 39.6, −4.8, −6.3 | 392 / 408 | 0.868 / 0.876 |
| III | 3,618 | −37.5, 9.1, 0.9 | 3,557 | 37.1, 11.5, 0.7 | 464 / 472 | 0.886 / 0.890 |
| IV | 3,326 | −31.7, 19.4, −7.2 | 3,221 | 31.6, 22.2, −7.5 | 423 / 419 | 0.886 / 0.881 |

- **`region_1`…`4` are the paper's I…IV.** The repository's `functional_mapping.xlsx` (684
  contacts, 3 outside the insula) assigns contacts in Ig1–3, Id2 and Id4 to region 1, Id3, Id5,
  Ia1 and Ia3 to region 2, Id6 and Id9 to region 3 and Id7, Id8 and Id10 to region 4, as the
  paper defines I–IV, except that the paper names Ia2 where the table has Ia3 (15 contacts). By
  its anterior/posterior column, region 1 is 172 posterior / 43 anterior contacts, region 2
  all posterior (194), regions 3 and 4 all anterior (179, 93).
- **2 mm labels.** A 2 mm voxel takes the region holding ≥ 4 of its eight 1 mm voxels; the
  2 mm grid matches `gray_matter_masks/gm_mask_canlab2023_coarse_fmriprep20_0_20.nii`
  (97×115×97, origin −96.5, −132.5, −78.5). The 2 mm parcels are 1.7–6.2% larger.
- **Overlap function.** The 1 mm atlas against itself gives Dice 1 for all eight parcels. One
  ROI (`aINS_L.nii` of DISCOVERIE's MIST set) passed as a path, as an `fmri_data` object and as a
  `region` object gives identical rows (5,352 mm³, 19.6% outside, 34.5% in III, 41.9% in IV).
- **Viewer.** Built pages load in headless Firefox up to NiiVue's WebGL2 context, which the
  server's headless Firefox does not provide; rendering itself was not checked on the server.

