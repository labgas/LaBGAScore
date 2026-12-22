# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Scope

This file is scoped to `secondlevel/`. The repo-root `CLAUDE.md` (one level up) covers repo-wide
concerns — DataLad project layout, cross-repo relationship to `CANlab_help_examples`, naming
conventions, header-normalization audit history — and is not repeated here.

**Documentation roles in this folder** (split 2026-12-22):

- `README.md` (the folder index) and the seven `README_*.md` guides are for people **running** the
  code: options, defaults, inputs, every `results` field, how to read the output, practical rules.
  The PLSR, PLS-DA and Elastic Net pipeline guides share one heading skeleton, and the three
  plotting guides another; keep a new option or field inside that structure, in all three where it
  applies. Some headings are linked from labgas.github.io (e.g. "The p-value uses a matched
  estimator", "Testing the global signal, and whether the pattern adds to it", "Residualizing the
  outcome (PLSR only)", and the index's `#scripts` and `#thresholding-tables-and-display-7-files`,
  the latter kept as an explicit `<a id>` above the renamed heading): do not rename or drop them.
- `VALIDATION.md` holds the **evidence** behind the defaults: benchmarks, null calibrations,
  bit-identical checks, defect histories with the dates after which results need a rerun, audit
  findings. Its headings follow the READMEs'. A new measurement goes there with its date; the
  README gets at most a one-line conclusion and a link.
- This file is **what not to break when editing**: invariants and pitfalls, with pointers to
  `VALIDATION.md` for the why. Not usage, not evidence.

Read the relevant README before changing a function, and update README, `VALIDATION.md` and the
function header together when behaviour changes.

## State of the work

The four ML pipelines (fold-wise covariate control, shared helpers, defect sweep), the TFCE stack
(permutation schemes, pTFCE retired, covariate-adjusted two-sample, signed output) and an audit of
the remaining `functions/` files are all done; every audit finding is fixed or resolved, and
`secondlevel/functions/` reports no parse errors and no `AGROW`/`NODEF`/`UNRCH` findings. Results
produced before this work are not numerically comparable with results after it. Details, numbers
and rerun dates: [`VALIDATION.md`](VALIDATION.md).

## Three layers, different contracts

- `scripts/` — **templates meant to be copied into a study's `code` subdataset and edited**, not
  library code. They are not standalone: they `load` `.mat` files produced by an earlier pipeline
  step and assume workspace variables set by other scripts (see "Cross-repo data flow"). Editing a
  script here changes the template for future studies, not any running analysis.
- `functions/` — generic, study-agnostic library code, called from `scripts/` here and from adapted
  copies in study repos. Safe to fix in place; behavior changes propagate to every caller.
- `classes/ProgressTracker.m` — the repo's only class. A `handle` progress/ETA printer that uses
  `drawnow limitrate` so it prints from inside `parfor`. Used by
  `functions/group_tfce_from_subject_maps.m` and by `decoding_toolbox/` one level up.

## The ML pipeline family

Four pipelines and three plotters form the largest subsystem here:

| Pipeline | Outcome | Estimator | Plotter |
|---|---|---|---|
| `PLSR_neuroimaging_pipeline` | continuous | `plsregress` | `plot_PLSR_diagnostics_neuroimaging` |
| `PLSDA_neuroimaging_pipeline` | binary | `plsregress` | `plot_PLSDA_diagnostics_neuroimaging` |
| `PLSDA_paired_neuroimaging_pipeline` | binary, within-subject | `plsregress` | (reuses the PLSDA plotter) |
| `ENet_neuroimaging_pipeline` | binary | `lassoglm` | `plot_ENet_diagnostics_neuroimaging` |

All take a `[n x p]` subjects × features matrix `X` (PET ROI binding, fMRI ROI betas, morphometry,
connectivity edges, graph metrics) plus an `opts` struct, and return one `results` struct.

**Shared skeleton, now genuinely shared.** Each pipeline body runs the same numbered stages —
`0. Defaults` → `1. Outcome preparation` → `2. Repeated nested CV` → global-signal baseline → final
model → stability metrics → `Permutation testing` → `Bootstrap CI (out-of-bag)` → `Learning curve`.
The per-fold helpers used to be local subfunctions copied into each file (`applyScaling` existed in
six copies, `capLV` in three). They are now **standalone files in `functions/`**, so a fix reaches
every caller:

| helper | role |
|---|---|
| `foldPreprocess` | the one entry point every fold uses: residualize, then scale |
| `residualizeFold` / `residualizeY` | train-only nuisance regression (truncated SVD, rank-safe) |
| `applyScaling` | train-only z-score / center / none |
| `capLV` | latent-variable cap; call on the **post**-preprocessing matrix |
| `validateCovariates` / `warnUnknownOptions` | up-front input and option checks |
| `quickCV_PLSR` / `quickCV_PLSDA{,_PR}` / `quickCV_PLSDA_core` / `quickCV_ENet{,_PR}` | fast tuned CV for permutation, learning curve, matched observed |
| `bootstrapOOB_{PLSR,PLSDA,ENet}` | one out-of-bag bootstrap replicate |
| `selectENetHyperparams` / `enetLambdaGrid` | fold-averaged ENet tuning on one shared lambda path |
| `globalBaselineCV` | cross-validated companion to the in-sample global baseline |
| `computeGlobalFeature` | the global feature (`mean`/`median`/`weighted`/handle); errors on an unknown name |
| `globalBaselineInference` | permutation null of `*_global_cv` (same estimator; substreams 5e6+) |
| `globalBootstrapOOB` | global model scored on the model's own bootstrap draw (paired model - global) |
| `setParforStream` | per-iteration substreams so `parfor` results are reproducible |
| `makeGroupedFolds` / `swapWithinSubjectLabels` / `quickGroupedCV` | paired-design subject blocking |

Note the naming: `quickCV` could not simply be lifted out, because PLSR's returned Q² and PLSDA's
returned AUC under the same name. They are split by estimator, matching the pre-existing
`quickCV_ENet` convention.

**Invariants the whole family relies on:**

- *Leakage-free preprocessing* — every fold calls `foldPreprocess`, which fits both the nuisance
  coefficients and the scaling constants on the training fold alone. Any refactor that centers,
  z-scores, or residualizes `X` before the CV loop silently invalidates every performance estimate
  downstream. This applies at **five** sites per pipeline: outer fold, inner tuning fold,
  `quickCV_*`, `bootstrapOOB_*`, and the interpretation-only final model.
- *Covariates travel as an explicit argument, never inside `opts`* — helpers take `C` alongside `X`.
  Bootstrap resampling and learning-curve subsampling reindex subjects, and a full-length covariate
  matrix reaching a subsetted `X` would misalign silently instead of erroring. `foldPreprocess`
  asserts matching row counts to turn that class of bug into a hard failure.
- *Order is residualize-then-scale* — decided once, in `foldPreprocess`, and nowhere else.
  Residualization lowers `rank(X)`, so `capLV` must see the post-residualization matrix.
- *Positive class = `max(Y)`* — binary pipelines binarize as `double(Y == max(Y))`.
- *Feature order is the atlas index* — atlas integer labels `1..p` must correspond to the column
  order of `X`. This convention is load-bearing across pipeline → plotter → atlas file; the plotters
  paint `results` values into a NIfTI by treating column `i` as atlas label `i`.
- *`results` is the interface* — the plotters are decoupled from the pipelines and consume only
  documented `results` fields (`VIP`, `stabilityZ`, `finalXLoadings`, selection frequencies, …),
  degrading gracefully when optional ones are absent. Adding a field is safe; renaming one breaks
  the plotter silently. The paired PLS-DA pipeline exists to feed the PLSDA plotter the same field
  names from a subject-blocked CV scheme (each subject appears exactly twice, once per class — it
  errors otherwise).
- *Inner folds preprocess themselves* — each inner tuning fold calls `foldPreprocess` on its own
  training part; never hand it the outer fold's constants. `selectENetHyperparams` therefore takes
  RAW training-fold features.
- *Permutation schemes are fixed by design* — Freedman-Lane on Y for PLSR (continuous outcome);
  plain label permutation for the three classifiers, valid because X is residualized in-fold and so
  already orthogonal to the covariates (the Kennedy scheme); the paired pipeline keeps its
  within-subject label swap, which preserves subject-level covariates exactly.
- *The p-value compares like with like* — `permutation_p` is computed against
  `results.quickCV_observed`, produced by the same tuned `quickCV_*` estimator as the null, with
  `(sum+1)/(n+1)`. Never test the nested-CV headline against a quickCV null, and never let the quick
  routine run untuned ([why](VALIDATION.md#the-p-value-uses-a-matched-estimator)).
- *`opts.residualizeY` must reach every Q² estimate* — nested CV, `quickCV_PLSR`,
  `bootstrapOOB_PLSR`, learning curve, global baseline. A new Q² site that ignores it repeats the
  pre-2026-12-02 defect ([VALIDATION](VALIDATION.md#residualizing-the-outcome-plsr-only)).
- *ENet tuning is fold-averaged, on one lambda path* — `selectENetHyperparams` averages AUC over
  inner folds and refits once; `enetLambdaGrid` supplies the same `opts.lambdaGrid` to the point
  estimate, the bootstrap and the null ([why](VALIDATION.md#elastic-net-hyperparameter-selection)).
- *Every random draw goes through `setParforStream`* — one substream per iteration, so results do
  not depend on pool size. New stages get their own substream offset (the global baseline uses 5e6)
  so adding them does not shift any existing result; check bit-identity on all `results` fields
  after such a change.
- *Aggregate across folds NaN-safely* — folds can be skipped by the rank and sample-size guards, so
  means and stability counts must use `'omitnan'`; a skipped fold must not turn a summary into NaN
  or count as "not selected". `quickCV_ENet` returns NaN, not 0.5, on total failure.
- *Unknown options warn* — `warnUnknownOptions` holds each pipeline's list of valid names; add a new
  option to it, or the pipeline will warn on its own option.
- *Plotters validate before writing anything* — `validateAtlasLabels`, `numel(roiNames) == p` and
  the `TopN` cap run before the first NIfTI or figure. Keep new checks above that point.
- *Keep static analysis clean* — preallocate (no `AGROW`), no builtin shadowing (`diag`, `path`).

## The TFCE stack

Layered, with an external dependency at the bottom:

```
group_tfce_from_subject_maps   % group inference: sign-flip / label-exchange permutation,
                               % optional Freedman-Lane covariate control, parfor over permutations
  └─ tfce_one_fmri_dat         % parfor-safe single-map transform; rebuilds a 3D volume from the
                               % masked vector and hands it to tfce_volume
       └─ tfce_volume          % sidedness/tail handling and the shared integration step
            └─ tfce_transform_3d   % classic TFCE (Smith & Nichols 2009), via bwconncomp
```

`decoding_toolbox/LaBGAScore_decoding_SVM_between_subjects.m` enters the same stack at
`tfce_volume`, so there is one TFCE implementation in the repo rather than two.
`tfce_fwe_from_null.m` turns a saved permutation null into max-statistic FWE p-values.

**One algorithm, deliberately.** The repo previously mixed classic TFCE with pTFCE, and the pTFCE
side was calling its dependency with mismatched arguments. Standardising on classic TFCE was chosen
because: `CanlabCore/Statistics_tools/searchlight_disti_Lukas.m` already uses `tfce_transform_3d`
correctly for the searchlight path; the options the whole ecosystem exposes (`H`, `E`, `conn`) are
classic-TFCE parameters that pTFCE does not have; pTFCE exists to avoid permutation, so using it
inside a permutation loop discards its only advantage while paying its costs (Z-map, resel count,
GRF assumptions); and classic TFCE is 10-13x faster in that loop
([measured](VALIDATION.md#the-tfce-stack)). `call_pTFCE.m` has been deleted and no `pTFCE` call
remains in the repo; do not reintroduce one.

**The integration step is shared.** `tfce_transform_3d` defaults to `dh = max(stat)/100`, a grid
derived from each map's own maximum, which inside a permutation loop gives every permuted map a
different grid. The observed map now fixes `dh` and all permutations reuse it (recorded as
`info.tfce_dh`). A per-map grid injects a small error straight into the null
([measured](VALIDATION.md#the-tfce-stack)).

**Permutation invariants in `group_tfce_from_subject_maps`** ([history](VALIDATION.md#the-tfce-stack)):

- *One-sample with covariates*: the intercept **is** the effect, so covariates are mean-centered
  and regressed out **without** an intercept column (`residualizeFold`). An intercept in the
  nuisance design makes Freedman-Lane add the effect back into every permuted dataset.
- *Two-sample*: hold the group labels fixed and permute the residuals. Applying one index to both
  permutes nothing.
- *`'twosample'` with covariates runs as `'regression'`* with a 0/1 group predictor (coded 1 for the
  lower group code, so the sign convention is unchanged): the OLS t of the group in
  `Y ~ 1 + group + covariates`. Without covariates `'twosample'` is the plain two-sample t.
  `'regression'` also accepts a binary predictor, which prep_3a v9.7 uses for multi-group designs
  (each group indicator against a reference).
- *Signed display, unsigned inference*: `tfce_dat` is `sign(t) .* TFCE` (one-sided `'neg'`:
  `-TFCE`), `info.t_real` the observed t; for `'twosample'` the internal t is lower code minus
  higher code, so the signed outputs are flipped (`display_sign`) to make positive = the higher
  group code is higher, matching the GLM's group regressor. Inference uses the unsigned
  `info.TFCE_real`; keep it that way.
- *`'parallel', false` must work*: nothing may assume the `parfor` progress queue exists.
- *Validating a null*: generate the covariate effect around the covariate's own mean,
  `Y = b*(cv - mean(cv)) + e`. With `Y = b*cv + e` the adjusted mean is nonzero and every scheme
  looks broken.

**Turning p-maps into something viewable:** `thresholded_fmri_data_from_statistic_image.m` (from an
in-memory `statistic_image`) and `thresholded_fmri_data_from_pval_nii.m` (from a p-value `.nii` on
disk) both take the p-map plus the *original statistic vector*, and return a thresholded
`fmri_data_st`, a `region` object, and a labeled table. They exist because CANlab's
`statistic_image.threshold()` does not handle non-standard statistics (AUC, TFCE); both do the
masking manually, through the shared `maskToSignificant`: never threshold such a map by the
*range* of significant values, because the p-value is not monotonic in the statistic for voxelwise
permutation p-values ([measured](VALIDATION.md#thresholding-tables-and-display)). Both return `[]`
for all outputs when nothing survives threshold — callers must check. They size their loops with
`numel(region_obj)`, not `height(region_table)`. `dice_statistic_image.m` /
`dice_statistic_image_by_roi.m` compare two thresholded maps; both use strict `p < threshold`,
like `thresholded_fmri_data_from_*`, and must stay in step. `LaBGAScore_bf_regression.m`
(2026-12-16) converts GLM t-maps to JZS Bayes factors with each regressor's effective n from the
design; prep_3a v9.6 uses it instead of CanlabCore's `estimateBayesFactor(t,'t')`, whose one-sample
formula is wrong for between-subject regressors. Neither Dice function looks at the sign;
`LaBGAScore_dice_conjunction.m` (2026-12-16) builds signed masks over a range of thresholds (incl.
proportional top-|t|) and adds CanlabCore's `conjunction`, for the fork's `c2i_dice_conjunction.m`.

**Before calling anything dead, check every repo.** "No callers anywhere in the repo" was twice
scoped to LaBGAScore only ([examples](VALIDATION.md#audit-status)).

## Cross-repo data flow

`scripts/` here sit **downstream of the `CANlab_help_examples` (LaBGAS fork) second-level templates**
and read their outputs:

- `LaBGAScore_secondlevel_roi_run_plot_PLS_ENet_pipeline.m` loads `image_names_and_setup.mat`,
  `roi_stats_<mygroupnamefield>_<scaling_string>_<results_suffix>.mat` (from
  `prep_3a_run_second_level_regression_and_save.m`) and the combined-ROI `.mat` from
  `LaBGAScore_atlas_rois_from_atlas.m`, then calls the pipelines above.
- `LaBGAScore_secondlevel_extractparcels_sessions.m` likewise loads `prep_3a` results — but from
  **two different runs**. Since v2.0 it takes **`results_suffix_parcel` and `results_suffix_roi`
  separately**, not one `results_suffix`: the parcel-wise and ROI results are normally written by
  different `prep_3a` variants carrying different suffixes (e.g. `parc_gm` from the parcelwise run
  and `vox_gm` from the voxel-wise one, which is what also produces `roi_stats_*`). A single value
  therefore finds at most one of the two files, and before v2.0 the other branch reported "no saved
  results" and `return`ed — which in a script aborted the surviving branch too.
- `LaBGAScore_secondlevel_extractclusters_sessions.m` is the **voxel-wise** counterpart, and reads
  `c2a`'s output rather than `prep_3a`'s, so run it after `c2a`, not just `prep_3a`. Since c2a v8.6
  (fork, 2026-12-03) the region objects are in their own `c2a_regions_<prep_3a results file>.mat`;
  before that c2a *appended* them to prep_3a's `regression_stats_and_maps_*.mat`, which prep_3a
  rewrites without `-append`, so every prep_3a rerun after c2a deleted them
  ([incident](VALIDATION.md#extraction-scripts)). `functions/LaBGAScore_c2a_region_file` finds whichever exists. Since v1.1
  the CSV columns are `r<region_index>_<label>` (`functions/LaBGAScore_cluster_key`): the index is
  the `region_index` column of c2a's printed tables, which sort rows alphabetically, so the old
  label + repeat-counter names ('M1_R_4') could not be matched to a report row. A `_key.csv`
  (index, label, size, peak/centre mm, statistic, source) and a `_regions.mat` (the objects used)
  are written next to each CSV. A TFCE correction c2a did not report (c2a tables only the one named
  in `tfce_correction`) is rebuilt as c2a would build it and its table printed in this script's
  own report, which is then the reference for the index.
  It is not the same operation as the parcel script: a parcel is a column of `datmatrix`, whereas the
  saved region objects carry geometry and statistic only (`dat` and `all_data` arrive `0×0`, because
  `c2a` builds them from thresholded statistic images, which have no subject dimension). Values are
  therefore extracted **spatially** from `contrast_data_objects.mat` with `@region/extract_data`.
  Three traps are documented in its header, all of which return wrong output rather than erroring:
  `@fmri_data/extract_roi_averages` rejects a region array; `region(img,'unique_mask_values')` yields
  one empty region on a continuous statistic map (the default `'contiguous_regions'` is correct, and
  is what `c2a` uses); and `region_objs_tfce_corr` holds only the one correction named by
  `tfce_correction`, so requesting the other and trusting it returns mislabelled clusters.

- `LaBGAScore_secondlevel_extract_direction.m` (2026-12-03) is the **single-session**
  counterpart of both: for one contrast of a between-subject GLM it extracts per-subject values in
  the surviving clusters, parcels and all a priori ROIs, and labels each unit by what the group
  difference consists of (per-group means against 0, read from the higher-coded group's side:
  "less deactivation in patient", "crossover", ...). Written to make the DISCOVERIE paper-1 vmPFC
  check repeatable, and reproduces it exactly ([numbers](VALIDATION.md#extraction-scripts)).
  Four things found by running it, not by reading:
  - **`c2a`'s voxel regions are not always in the file.** A later `prep_3a` rerun rewrites
    `regression_stats_and_maps_*.mat` without them (model_2h). The `fdr`/`unc` branches then rebuild
    the clusters from the saved t map exactly as `c2a` does (`threshold(t,q,'fdr','k',k)`, `region`,
    drop below k, atlas labels) and say so.
  - **`atlas_granularity` 1 must not be downsampled**: `downsample_parcellation` rejects
    `'labels_1'`, and `c2a` only downsamples above 1. `extractparcels_sessions.m` had the same
    unguarded call; fixed in its v2.1 (2026-12-03), which also takes the saved granularity.
  - **The parcel-wise run's own granularity can differ from the workspace's** (the one saved in
    `parcelwise_stats_and_maps_*.mat` vs `a2_set_default_options`), so the saved value wins.
  - **Row alignment is checked, not assumed:** the regressor rebuilt from `DAT` (with
    `subject_filter` and `design_covs` as in `prep_3a`) must equal the fit's `X` column row by row,
    and the parcel/ROI row counts must match; the regressor's OLS beta on the extracted values is
    compared with the fitted betas (close but not identical after a robust fit).

Consequence: option variables such as `mygroupnamefield`, the `results_suffix` value(s),
`myscaling_glm`, `atlasname_glm`, `roi_modelname`, and `roi_set_name` **must match the values used in
the upstream `prep_3a` / `a2_set_default_options` run**, or the `load` finds no file or the wrong one. Directories
come from `prep/LaBGAScore_prep_s0_define_directories.m`. Two helpers used by these scripts live
outside this folder: `clean/LaBGAScore_smart_parallel_pool_setup.m` and
`figures/save_all_open_figures_smart.m`.

The remaining scripts stand apart: `LaBGAScore_secondlevel_MS_mat_pipeline.m` builds an SPM batch for
the MACS toolbox model space; `LaBGAScore_secondlevel_mvpa_beta_maps_conn.m` runs MVPA regression on
CONN-toolbox connectivity maps (explicitly *not* yet adapted to the standard LaBGAS dataset layout);
`LaBGAScore_secondlevel_ooFmriDataObjML_example.m` is illustrative only and assumes `fmri_dat` and
several options already exist in the workspace.

## Dependencies used in this folder

Beyond CANlab (`fmri_data_st`, `statistic_image`, `atlas`, `region`) and SPM12: **Statistics and
Machine Learning Toolbox** (`plsregress`, `lassoglm`, `perfcurve`, `cvpartition`, `fitglm`,
`robustfit`) is required by every ML pipeline; **Image Processing Toolbox** (`bwconncomp`) by
`tfce_transform_3d`; **Parallel Computing Toolbox** by the `parfor` loops in the three main pipelines
and the TFCE group function. The plotters call SPM directly (`spm_vol`, `spm_read_vols`,
`spm_write_vol`) to write NIfTI maps. `fmri_data_st` lives in the `canlab_single_trials` repo,
which must be on the path for the TFCE functions. External, not vendored: **MACS toolbox**,
**ooFmriDataObjML**, **CONN** (pTFCE is no longer used anywhere in the repo).

## Checks

No build system, test suite, or CI. Static analysis over this subtree only, run from the
MATLAB prompt (LaBGAS runs its scripts from the MATLAB command line, not the shell):

```
addpath(genpath('..')); LaBGAScore_check_all_scripts(pwd)
```

`checkcode` catches parse errors but not undefined variables, missing functions, or wrong indexing —
the defect classes that actually occur here. Read the code path; don't rely on it.

Two further checkers live in the repo root's `clean/`, aimed at *option-ordering* failures
`checkcode` is provably blind to (it reports zero messages on either of their positive controls):
`use_before_def.py` (an option read above the line that defines it) and `set_after_use.py` (an
option set below the line that already consumed it). They take a directory of scripts, so they
apply to a study's model folder rather than to this one. `clean/checker_positive_controls/run_controls.sh`
verifies both still work. See the repo-root README, "Tests, CI, and the script checkers".

## Conventions

Files in `functions/` use MATLAB's standard function help-text convention (H1 line, `USAGE`,
`INPUTS`, `OUTPUTS`, `See also`). Files in `scripts/` use the repo's script-header convention
(`%% scriptname.m` title, asterisked `*USAGE*` / `*OPTIONS*` / `*DEPENDENCIES*` / `*NOTES*` sections,
dashed separators, then an author/date/version block ending in a `last modified: YYYY/MM/DD` line).
Script `*OPTIONS*` blocks document the user-editable variables in the `USER SETTINGS — EDIT THESE`
section at the top of the body; keep the two in sync when adding an option.

## Start from the repo, not from a sibling study

**Always build a study's scripts from the most recent version in the repo.** Use
an older study's copies only as an *example* of which study-specific adaptations
to make, never as the thing you copy and rename.

**Why:** study copies are frozen when they are made and then drift, by hundreds of lines and
missing upstream fixes ([measured](VALIDATION.md#building-from-the-repo)).

**How to apply:** copy the template, then port only the genuinely
study-specific values from the old copy. Distinguish those from stale defaults by
checking the template's own history - `git log -L '/^<option> /,+1:<file>'`; in the
measured case two of five option differences were former template defaults, not study choices.
