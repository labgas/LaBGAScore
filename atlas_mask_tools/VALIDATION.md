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
