# Validation, benchmarks and defect history

The evidence behind the defaults in `secondlevel/`: simulations, null calibrations,
equivalence checks, defects found and how their fixes were tested. Usage is in
[`README.md`](README.md) (the folder index) and the seven `README_*.md` guides; what not
to break when editing is in [`CLAUDE.md`](CLAUDE.md). Sections follow the headings of the
README each one supports.

Every number here is a **dated measurement** on synthetic data or on one named dataset.
Re-derive it before relying on it for a different design.

## Contents

- [ML pipelines (PLSR, PLS-DA, Elastic Net)](#ml-pipelines-plsr-pls-da-elastic-net)
  - [Do not pre-residualize](#do-not-pre-residualize)
  - [Residualizing the outcome (PLSR only)](#residualizing-the-outcome-plsr-only)
  - [Reproducibility](#reproducibility)
  - [Elastic Net hyperparameter selection](#elastic-net-hyperparameter-selection)
  - [Global baseline model](#global-baseline-model)
  - [The p-value uses a matched estimator](#the-p-value-uses-a-matched-estimator)
  - [Other defects fixed in the overhaul](#other-defects-fixed-in-the-overhaul)
  - [Plotter input contracts](#plotter-input-contracts)
- [The TFCE stack](#the-tfce-stack)
- [Thresholding, tables and display](#thresholding-tables-and-display)
- [PDM](#pdm)
- [Building from the repo](#building-from-the-repo)
- [Extraction scripts](#extraction-scripts)
- [Audit status](#audit-status)

## ML pipelines (PLSR, PLS-DA, Elastic Net)

The four pipelines were reworked along three axes: fold-wise covariate residualization,
de-duplication of the local subfunctions into shared `functions/` files, and a defect
sweep. **Results produced before this work are not numerically comparable to results
produced after it**, and prior Elastic Net results in particular were selected by a
flawed tuning rule.

The de-duplication was a prerequisite for the covariate work, not a parallel cleanup:
covariate handling has to reach five preprocessing sites per pipeline, and duplicated
helpers (`applyScaling` existed in six copies, `capLV` in three) would have meant twenty
chances to miss one. The extraction was verified behaviour-preserving by diffing all 148
`results` fields across the four pipelines before and after, under a serial pool.

### Do not pre-residualize

Before the overhaul the pipelines had no way to control for covariates inside the CV
loop, and both calling scripts instructed users to residualize the feature matrix before
running the pipeline. That fits the nuisance model on all subjects, so each test fold
influences the coefficients later used to transform it.

**The direction of the resulting bias is not the intuitive one.** Measured on synthetic
data where a covariate drives *all* the apparent association, so that the correct answer
is chance:

| route | PLS-DA AUC (chance 0.5) | PLSR Q² (chance ≈ 0) |
|---|---|---|
| raw X, no control | 0.914 | +0.730 |
| pre-residualized full matrix | **0.332** | **−0.766** |
| fold-wise (`opts.covariates`) | **0.525** | **−0.081** |

Full-sample residualization lands far *below* chance, not above: over-removal subtracts a
component estimated partly from the test fold, which inverts the test-fold relationship.
This matches the known result that confound regression on a full dataset can produce
systematically below-chance decoding. Where X carries genuine signal beyond the confound,
the two routes agree closely (AUC 0.720 vs 0.731).

So the case for the fold-wise version is that it is **unbiased and leakage-free**,
returning the right answer in both regimes, not that it removes optimism.

### Residualizing the outcome (PLSR only)

**Before 2026-12-02 only the nested CV and the final model honoured
`opts.residualizeY`**: `quickCV_PLSR` and `bootstrapOOB_PLSR` always used raw Y, so with
`true` the permutation p-value, `Q2_CI` and the learning curve described the raw-Y Q²
while `results.Q2` was the partial one. Runs with `true` from before that date should be
rerun. Runs with the default `false` are unaffected (verified bit-identical). No LaBGAS
study had used `true` at that point.

### Reproducibility

Before the overhaul the permutation, bootstrap and learning-curve stages drew their
randomness on `parfor` workers, whose streams the client seed never reached. For Elastic
Net the entire nested-CV stage was affected, so even the headline AUC varied between
runs. Every iteration is now seeded via `setParforStream`; results were verified
identical across 2- and 4-worker pools.

### Elastic Net hyperparameter selection

The old inline search maximized a **single inner fold's** AUC over a flattened alpha ×
fold × lambda grid, with the running best never reset per alpha, so hyperparameters were
chosen by the luckiest fold. It did not inflate the outer AUC (the outer test fold is held
out from selection), but on true-null data with the production grid it selected roughly
**20x too little regularization: median lambda 0.068 vs 1.47** for fold-averaged
selection, giving unstable, dense weight maps. Now fold-averaged with a single refit, via
`selectENetHyperparams` (its header has the outer-AUC variability figures).

`opts.tuneRule = '1se'` (default) against `'max'`: measured on data with real signal,
`'1se'` cost about 0.01 AUC while selecting far stronger regularization.

### Global baseline model

- **`opts.globalFun` typos.** Until 2026-12-02 an unrecognised name (e.g. `'medain'`)
  silently fell back to the mean. Any other value than the documented ones is now an
  error.
- **Adding the global inference fields changed no existing result.** The global
  permutations use their own random-number substreams (`setParforStream` offset 5e6) and
  the bootstrap reuses the model's own draws; verified field by field, bit-identical, on
  all three pipelines (2026-12-02).

### The p-value uses a matched estimator

The null distribution is produced by the quick CV routine (`quickCV_*`), the headline
number by repeated nested CV. Those are two different estimators, and the quick routine
previously also ran **untuned** (for PLS, at the maximum number of latent variables),
which overfits permuted data much harder than the tuned estimator overfits real data.
The null therefore sat far below the observed value.

Measured on true-null data, that mismatch produced a **false-positive rate near 40 % at
alpha = 0.05** (mean p 0.10 where it should be about 0.5). Matching the estimator on both
sides (`results.quickCV_observed`) restores calibration; the quick routine now also tunes
internally, which additionally recovers power. **p-values from runs predating this
change are inflated.**

### Other defects fixed in the overhaul

In rough order of severity:

- *Inner folds inherited the outer fold's preprocessing constants* in three of four
  pipelines. Each inner fold now preprocesses itself. (The paired pipeline always had.)
- *NaN poisoning*: a single skipped fold turned `meanFeatureWeight` into all-NaN in PLSDA
  and ENet, and ENet's `featureStability` counted NaN columns as "not selected".
- *ENet used three different lambda paths* for the point estimate, the CI and the null;
  unified on `opts.lambdaGrid` via `enetLambdaGrid`.
- Missing small-sample guards in the PLSDA quick-CV helpers; `quickCV_ENet` returning 0.5
  rather than NaN on total failure; the PR permutation histogram plotting the ROC vector;
  a local variable named `diag` shadowing the builtin.
- `opts.nrepeats` in both calling scripts was never read (the pipelines read `nRepeats`),
  so the option silently did nothing. `warnUnknownOptions` now catches this class of bug.
- PLSR's four held-out-prediction vectors grew by concatenation on every outer fold (the
  last `AGROW` in `functions/`). They are preallocated to `n*nRepeats` and trimmed to the
  rows actually filled; verified bit-identical across all 169 `results` fields, and
  separately on a rank-deficient input where every fold skips (the vectors come back
  empty rather than NaN-padded).

### Plotter input contracts

The three plotters now check three requirements up front, before any NIfTI or figure is
written. What each check replaced:

- **Atlas labels `1..p`** (`validateAtlasLabels`). The old guard only tested
  `max(labels) < p`, which misses the case that actually bites: **gaps**. With labels
  `[1 2 5 7 9]` and `p = 5`, `max(labels)` is 9 so nothing fired, yet features 3 and 4
  matched no voxels and were dropped, and feature 5 was painted onto atlas label 5, the
  *third* ROI in the set. The result looked like a perfectly normal brain map. Gaps arise
  whenever an ROI loses all of its voxels during masking or resampling. Verified end to
  end through the real plotter: a contiguous atlas runs clean, `[1 2 5 7 9]` with `p = 5`
  is blocked, and an atlas with extra regions runs with a warning.
- **`numel(roiNames) == p`.** Too few names used to throw part way through, after the
  NIfTIs had been written; too many, or names from a different ROI set, silently
  mislabelled every row of `ROI_table`. Verified: 3 or 8 names against 5 features are
  both rejected.
- **`TopN` capped at `p`** (PLSR and PLSDA plotters). With the default `TopN = 20` and
  fewer than 20 features the top-weights block threw "Index exceeds the number of array
  elements", again after the NIfTIs were written.

## The TFCE stack

**Permutation schemes in `group_tfce_from_subject_maps`.** Both designs produced invalid
inference, and neither problem was confined to covariates.

- *One-sample with covariates could never reject.* The nuisance design carried a column
  of ones, but for a one-sample test the intercept **is** the effect of interest, so the
  group mean was swept into `Y_hat` and Freedman-Lane added it back into every permuted
  dataset. Covariates are now mean-centered and regressed out without an intercept
  column, via `residualizeFold`.
- *Two-sample had almost no power, with or without covariates.* `perm_idx` was applied to
  both the residuals and the group labels, which preserves their pairing and so permutes
  nothing: the permuted group sets are the observed ones, reordered. The t-statistic is
  then bit-identical to the observed (verified 200/200). End to end through pTFCE the
  maps differed only in the last bits, because floating-point summation is not
  associative: the null took **2 distinct values across 40 permutations**, sd 0.011
  against 0.608 for the fixed version, so p-values were decided by rounding noise. Labels
  are now held fixed while the residuals are permuted.
- `send(q,1)` ran unconditionally although `q` only existed when `'parallel'` was true,
  so that documented option errored (`Unrecognized function or variable 'q'` under
  `'parallel',false`, reproduced live) instead of disabling parallelism. Now guarded and
  honoured via `parfor`'s worker cap.

Measured on synthetic data with a known answer (n = 40, 200 datasets; nominal 0.05 has a
95 % interval of [0.020 0.080]):

| design | before → after, false positives | mean p | power |
|---|---|---|---|
| one-sample | 0.000 → **0.055** | 0.972 → 0.502 | 0.00 → **1.00** |
| two-sample | 0.060 → **0.040** | 0.475 → 0.532 | 0.10 → **1.00** |

Re-verified end to end against real CANlab / SPM12 / pTFCE. On data containing a genuine
effect, `p_global` pre-fix vs post-fix:

| design | pre-fix | post-fix |
|---|---|---|
| one-sample, no covariates | 0.0244 | 0.0244 |
| one-sample, **with covariates** | **1.0000** | **0.0244** |
| two-sample, no covariates | 0.4634 | **0.0244** |
| two-sample, with covariates | 0.4146 | **0.0244** |

**Any TFCE result from this function predating that fix should be re-run.**

*Constructing the null correctly is subtler than it looks, and cost two rounds of
measurement.* The covariate-adjusted mean is only zero if the covariate effect is
generated around the covariate's own mean, `Y = b*(cv - mean(cv)) + e`. Validating
against `Y = b*cv + e` makes every scheme look broken, because the adjusted mean is then
`b*mean(cv)`, nonzero in any finite sample.

**pTFCE was called with entirely the wrong arguments**, and was retired. The installed
signature is `pTFCE(imgZ, mask, Rd, V, Nh, Zest, C, verbose)` while `call_pTFCE` passed
`(vol, voxsize, H, E, conn)`; pTFCE's `switch nargin` handles only cases 1-4, so the 6-
and 5-argument attempts always failed and every call fell through to the 4-argument form,
where `mask` got a scalar voxel size (never used in pTFCE's body) and `Rd`/`V` got H = 2
and E = 0.5 instead of a resel count and a voxel count. pTFCE has no `H` or `E` parameter
at all, and `conn` never reached it. Measured impact: within a map the wrong
parameterisation was exactly rank-preserving (Spearman 1.0000), so the spatial pattern
survived, but values were inflated (max 7.00 vs 4.11), and across maps the rank
correlation was 0.9654, so permutation p-values were approximately but not exactly right.
The same bug existed inline in `decoding_toolbox/LaBGAScore_decoding_SVM_between_subjects.m`
and was fixed in the same change. All TFCE numbers changed; results predating this must
be re-run. Classic TFCE is also 10-13x faster inside the permutation loop: 0.50 s vs
6.36 s per map on a 64 × 76 × 64 volume, i.e. 8 min vs 106 min at nPerm = 1000.

**Shared integration step.** `tfce_transform_3d` defaults to `dh = max(stat)/100`, so
inside a permutation loop every permuted map got a different grid. Measured effect: ~0.6 %
difference in the TFCE maximum and a rank correlation of 0.995, small but injected
straight into the null. The observed map now fixes `dh` for all permutations.

**`'twosample'` with covariates tested the wrong statistic** (fixed 2026-12-16). The
observed map was the two-sample t on the RAW maps, so with covariates it was the
unadjusted group difference, while the Freedman-Lane null regressed the covariates out
without the group (which absorbs part of the group effect when the two are correlated).
The map shown was therefore not the adjusted effect, and the test lost power when group
and covariate were correlated. Affected runs: any prep_3a group design with
`nuisance_covs` and `doTFCE` (audit 2026-12-16: proj_discoverie model_2n/2o and the
superseded 2a-2g; proj_cfs model_2b, whose TFCE was never reported).

**`tfce_dat` lost its sign** (fixed 2026-12-17). Two-sided TFCE is
`max(TFCE(+t), TFCE(-t)) >= 0`, and `tfce_dat` held exactly that, so c2a/prep_3a drew
every cluster in one colour scale and listed it under "Positive Effects" (in DISCOVERIE
model_2p the "positive" frontal-pole cluster was IBS < HC, t = -5.0). Inference uses the
unsigned `info.TFCE_real` and is bit-identical to before (tested on all four designs,
both one-sided tails). c2a v9.0 signs results saved before this date from the GLM t-map
of the same regressor.

**`tfce_one_fmri_dat`'s `switch sidedness` had no `otherwise`**, leaving `tf` undefined.
Resolved by the TFCE overhaul: that switch now lives in `tfce_volume`, which validates
both `sidedness` and `tail` with identified errors.

## Thresholding, tables and display

**`thresholded_fmri_data_from_statistic_image` / `_from_pval_nii` thresholded by value,
not by significance.** Both computed the significant voxels, then called
`threshold([min(sig)-0.001 max(sig)+0.001], 'raw-between', ...)`, which keeps *every*
voxel whose statistic falls in that range, significant or not. That is only equivalent to
masking when the p-value is monotonic in the statistic, which it is not for voxelwise
permutation p-values (each voxel has its own null); and `0.001` is a hardcoded absolute
tolerance on an arbitrary statistic scale. Fixed via the shared `maskToSignificant`.
Measured through CANlab's real `threshold` method on a case with 159 significant voxels:
the old path kept **2544** voxels (2385 of them not significant), the new path keeps
**exactly 159**.

Further errors fixed in the same two functions and in the table code:

- Both `thresholded_fmri_data_from_*` preallocated with `height(region_table)` but looped
  over `size(region_obj,2)`. If those differed the array grew silently and the
  write-back failed with a table-height error. Both now use `numel(region_obj)`; a
  genuine mismatch warns and returns the un-augmented table.
- `region_table.minP = []` errored when the table had no `minP` column (assigning `[]`
  deletes a variable, and deleting a non-existent one is an error). Now guarded.
- `thresholded_fmri_data_from_pval_nii` shadowed the builtin `path` (renamed `out_dir`).

**Dice.** `dice_statistic_image` thresholded with `p <= threshold` while
`dice_statistic_image_by_roi` used `p < threshold`, so the pair disagreed on voxels
exactly at the threshold; both now use strict `<`, matching `thresholded_fmri_data_from_*`.
`dice_statistic_image_by_roi` checked nothing: it now verifies input types, a shared voxel
space for both images and `roi_img`, `binary_mask` sizes, that p-values exist when no mask
is given, and rejects a continuous map as `roi_img`; its option `switch` gained the
`otherwise` error its sibling always had, and its accumulators are preallocated rather
than grown. `dice_statistic_image` lost a commented-out "repair geometry" block and gained
its sibling's binary-mask size check. Verified that the whole-image and per-ROI counts
agree over the labelled voxels.

**`LaBGAScore_bf_regression`** (2026-12-16) replaces `estimateBayesFactor(t,'t')` in
prep_3a v9.6, which treated every t as a one-sample test with all N and so overstated the
evidence for H0 of between-subject effects (proj_cfs model_2c_IOM, 23 vs 47: floor BF10
0.131 instead of 0.259). Validated against `t1smpbf` (intercept-only) and direct
two-sample integration.

## PDM

A top-level `LaBGAScore_pdm_regenerate_reports.m`, which rebuilt reports for a hardcoded
list of since-deleted models, was removed on 2026-10-26; it is in git history.
`LaBGAScore_pdm_report_image` does the same job for any model.

## Building from the repo

Measured 2026-10-01, `proj_bitter-reward`'s second-level copies were behind the current
templates by 66 lines (`a_set_up_paths`), 144 (`a2_set_default_options`), 460 (`prep_2`)
and 628 (`prep_3`); the last two are `core_scripts_to_run_without_modifying`, so more
than half the current script was missing. Two fixes already upstream were absent,
including the `scriptsdir`/`modelname_2nd` correction that sends a variant model's scripts
dir at the wrong model. Of five option differences in `a2_set_default_options` on that
date, two (`atlasname_glm = 'canlab2023_fine_2mm'`, `similarity_metric_sigs =
'dotproduct'`) were former template defaults rather than study choices, and only three
(`doroi_analysis`, `keyword_sigs`, `subjs2exclude_data`) were real.

## Extraction scripts

- **c2a region objects lost on prep_3a reruns.** Before c2a v8.6 (fork, 2026-12-03) c2a
  appended its region objects to prep_3a's `regression_stats_and_maps_*.mat`, which
  prep_3a rewrites without `-append`; on 2-3 October 2026 that removed them from 7 models
  in 3 studies.
- **`LaBGAScore_secondlevel_extract_direction.m`** reproduces the DISCOVERIE paper-1 vmPFC
  check exactly on model_2h (vmPFC HC -0.886, IBS -0.256). On model_2h the parcel-wise
  run's saved granularity was 3 against 1 in `a2_set_default_options`, and the
  regressor's OLS beta on the extracted values correlated r = .988 with the fitted betas
  (a robust fit, so close but not identical).

## Audit status

After the ML family and `group_tfce_from_subject_maps` were overhauled, the remaining
`functions/` files were read through: **nine hard errors and three silently-wrong-output
findings, all now fixed or resolved** (the items above under plotters, TFCE and
thresholding). `secondlevel/functions/` reports no parse errors and no
`AGROW`/`NODEF`/`UNRCH` Code Analyzer findings.

`pvals_from_ranks` was deleted: it had no callers in any repo on this machine, it
assigned arbitrary distinct p-values to tied statistics (a real problem for TFCE maps,
which are full of ties at zero), and despite its comment it computed a *spatial rank
across voxels* rather than a p-value against a null. `call_pTFCE.m` was deleted with the
pTFCE retirement.

"No callers anywhere in the repo" was twice wrongly scoped to LaBGAScore only:
`tfce_transform_3d` is called by `CanlabCore/Statistics_tools/searchlight_disti_Lukas.m`,
and `thresholded_fmri_data_from_statistic_image` by the fork's `c2_SVM_contrasts_masked.m`.
