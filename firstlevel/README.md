# firstlevel — LaBGAS first-level fMRI analysis

Reference documentation for the task-fMRI first-level scripts in this folder. It documents
what LaBGAScore itself adds — the `LaBGAS_options` structure, the noise model, the
inter-script handoff, and what lands on disk — and links out to CANlab for the `DSGN`
structure and the SPM machinery underneath, rather than restating them.

The **pharmacological-challenge (phMRI) chain** (`s1b`/`s2b`/`s3b`/`s3c`) is a separate
family that does not use `canlab_glm_*` at all; it has its own guide,
[`README_phMRI.md`](README_phMRI.md).

For the **step-by-step procedure** — creating the `firstlevel` DataLad subdataset,
downloading and renaming these scripts into your study's `code` subdataset, running them,
and saving the output with `datalad save` — see the *First-level analysis* section of
[`LaBGAS_fMRI_analysis_workflow.md`](../LaBGAS_fMRI_analysis_workflow.md). That procedure
is not repeated here.

The evidence behind the defaults — the motion regressor audit, end-to-end checks, and
which older study copies need rerunning — is in [`VALIDATION.md`](VALIDATION.md).

## Contents

- [What this is](#what-this-is)
- [The scripts](#the-scripts)
- [How the scripts hand off](#how-the-scripts-hand-off)
- [`LaBGAS_options`](#labgas_options)
- [The `DSGN` structure](#the-dsgn-structure)
- [Contrast order is a cross-repo contract](#contrast-order-is-a-cross-repo-contract)
- [The noise model](#the-noise-model)
- [Parametric modulators](#parametric-modulators)
- [Single-trial models](#single-trial-models)
- [What lands on disk](#what-lands-on-disk)
- [Provenance](#provenance)
- [The multisession/multitask variant](#the-multisessionmultitask-variant)
- [`functions/`](#functions)
- [Dependencies](#dependencies)
- [Known limitations](#known-limitations)

## What this is

These scripts fit subject-level (first-level) GLMs on fMRIPrep-preprocessed, smoothed BOLD
data using SPM12 through CANlab's `canlab_glm_*` batch tools, and produce the contrast
images that group-level analysis consumes.

Where they sit in the LaBGAS workflow:

```
prep/                          firstlevel/  (this folder)         CANlab_help_examples
                                                                  (LaBGAS fork)
prep_s0_define_directories  →  s1_options_dsgn_struct         →   Second_level_analysis_
prep_s1_write_events_tsv    →  s2_fit_model                       template_scripts/
prep_s2_smooth              →  s3_diagnose_model
```

Upstream, `prep/` converts to BIDS, writes `events.tsv` files, and smooths the fMRIPrep
output. Downstream, the second-level templates live in the LaBGAS fork of
[`CANlab_help_examples`](https://github.com/labgas/CANlab_help_examples/tree/master/Second_level_analysis_template_scripts)
and read this folder's `DSGN` structure and `con_*.nii` images directly — see
[Contrast order is a cross-repo contract](#contrast-order-is-a-cross-repo-contract).

Like everything in LaBGAScore, these are **templates to copy into a study's `code`
subdataset and adapt**, not library code. Editing a script here changes the template for
future studies, not any running analysis.

## The scripts

| Script | Role | Study-specific? |
|---|---|---|
| [`LaBGAScore_firstlevel_s1_options_dsgn_struct.m`](LaBGAScore_firstlevel_s1_options_dsgn_struct.m) | Sets `LaBGAS_options` and builds the CANlab `DSGN` structure: conditions, parametric modulators, contrasts, timing | **Yes** — heavily. The version in the repo is a worked example from [`proj_erythritol_4a`](https://gin.g-node.org/labgas/proj_erythritol_4a) |
| [`LaBGAScore_firstlevel_s2_fit_model.m`](LaBGAScore_firstlevel_s2_fit_model.m) | Does the work: dependency checks, directory structure, noise regressors, onsets/durations/pmods, design plots, model estimation, contrasts, diagnostics | No — only the two generic script names at the marked lines need renaming |
| [`LaBGAScore_firstlevel_s3_diagnose_model.m`](LaBGAScore_firstlevel_s3_diagnose_model.m) | Publishes the per-subject diagnostic HTML report (design, collinearity, VIFs, thresholded contrast montages) | No — and **not for standalone use**; `s2` publishes it |
| [`LaBGAScore_firstlevel_s1a_options_dsgn_multisess_multitask.m`](LaBGAScore_firstlevel_s1a_options_dsgn_multisess_multitask.m) | `s1` for designs with more than one session and/or more than one task | **Yes** |
| [`LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m`](LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m) | `s2` for the same | No |

`s1`/`s2` and `s1a`/`s2a` are alternatives, not steps: pick the pair that matches your
design. Both pairs publish the same `s3`.

> **Build these from the repo, not from another study's copies.** Copying a
> previous study's renamed scripts and search-replacing the prefix is tempting,
> because they already carry the study-specific settings - but those copies were
> frozen when made and drift, by hundreds of lines and missed fixes (measured in
> [`VALIDATION.md`](VALIDATION.md#the-scripts-drift-of-study-copies)). Download fresh and port only the genuinely
> study-specific values; check the template's history
> (`git log -L '/^<option> /,+1:<file>'`) to tell a real study choice from a
> default that has since moved on.

## How the scripts hand off

These are **scripts, not functions**. They take no arguments and return nothing; all state
travels through the base MATLAB workspace, and each step chains to the previous one through
an `exist` guard:

- `s2` checks `if ~exist('DSGN','var')` and runs `s1` itself when the design structure is
  not already in the workspace
  ([`s2:133`](LaBGAScore_firstlevel_s2_fit_model.m#L133)).
- `s1` (and `s1a`, `s1b`) call
  [`prep/LaBGAScore_prep_s0_define_directories.m`](../prep/LaBGAScore_prep_s0_define_directories.m),
  which derives `rootdir`, `BIDSdir`, `derivdir`, `codedir`, `spmrootdir` and the subject
  lists from the current working directory.
- `s2` publishes `s3` at the end of each subject's iteration, which is why `s3` can rely on
  `subjfirstdir`, `DSGN` and `LaBGAS_options` already existing.

Three consequences worth internalising:

1. **You run `s2` only.** It runs `s1` and `s3` for you.
2. **Run it with the superdataset root as the working directory** (e.g.
   `/data/proj_erythritol/proj_erythritol_4a`). `prep_s0` derives every path from `pwd`;
   run from anywhere else and the directory detection is wrong.
3. **Variable names in `prep_s0` are an interface.** Renaming `rootdir`, `derivdir`,
   `BIDSdir` or the subject-list variables silently breaks every script downstream of it,
   in this repo and in the second-level fork.

## `LaBGAS_options`

LaBGAScore's own options structure, set at the top of `s1`/`s1a` and consumed by `s2`/`s3`.
The values below are the LaBGAS defaults as shipped; they may be study-specific, so discuss
with Lukas if in doubt.

### `LaBGAS_options.mandatory`

| Field | Default | Meaning |
|---|---|---|
| `spike_def` | `'fMRIprep'` | Source of spike regressors. `'fMRIprep'` uses fMRIPrep's `motion_outlier` columns (thresholds set by fMRIPrep's `--fd-spike-threshold`/`--dvars-spike-threshold`). `'CANlab'` uses [`scn_session_spike_id`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/diagnostics/scn_session_spike_id.m) (Mahalanobis distance) plus DVARS |
| `omit_spike_trials` | `'no'` | Whether to drop trials whose onset coincides with a spike. **Not recommended** — LaBGAS prefers to handle this later, from VIFs in single-trial models |
| `spikes_percent_threshold` | `0.15` | Proportion of volumes flagged as spikes above which a warning is printed |
| `vif_thresh` | `2` | Variance inflation factor above which `s3` flags a regressor. Sensible range 1.3 (stringent) to 5 (lenient) |

`movement_reg_quadratic` (default `false` in `s1`, `s1a` and `s1b`; `true` in `s1`/`s1b`
before 2026-12-22) sits directly on `LaBGAS_options`, not under `mandatory`; set it `true`
to add the quadratic terms of the motion parameters and their derivatives. The default
follows the motion regressor audit (variant C, first applied in proj_discoverie's re-analysis): it kept essentially all of the correction at
lower collinearity — see [`VALIDATION.md`](VALIDATION.md#variant-c--dropping-the-quadratics).

### `LaBGAS_options.subjs2analyze` (optional)

Cell array of subject directory names in `derivdir` to analyse, e.g.
`sort({'sub-01','sub-02'})`. Leave it empty (or comment it out) to loop over every subject.
A name that is not present in `derivdir` raises an error naming the offending subject.

### `LaBGAS_options.spikes`

| Field | Default | Meaning |
|---|---|---|
| `dvars_threshold` | `2` | Standardized DVARS above which a volume counts as a spike. **Required** when `spike_def = 'CANlab'`; `s1` errors if it is missing. CANlab's own default is 3, which LaBGAS considers lenient |
| `spike_additional_vols` | `0` | Number of volumes after each spike to additionally regress out. **Not recommended**: the approach comes from resting-state work, and it creates missingness that is not at random in task data |

### `LaBGAS_options.pmods`

Required only if your design has parametric modulators. See
[Parametric modulators](#parametric-modulators).

| Field | Default | Meaning |
|---|---|---|
| `pmod_polynom` | `1` | Polynomial expansion of the modulator; 2 or 3 for quadratic/cubic. SPM orthogonalises each power on the lower ones. Not combinable with `pmod_ortho_off` |
| `pmod_name` | `'rating'` | Column of the modulator in the `events.tsv` files. A cell array, e.g. `{'level','rating'}`, gives several modulators per condition, entered in that order |
| `pmod_ortho_off` | `false` | `false`: SPM centres each modulator per condition and orthogonalises several serially. `true`: no orthogonalisation; the modulators are centred per condition by LaBGAS and `s2` sets `DSGN.orth_off`, which applies to every condition and to time modulation |
| `pmod_type` | `'parametric_standard'` | The only model SPM fits: an unmodulated regressor plus one modulated regressor per modulator. `'parametric_singleregressor'` errors (it used to change only the design plot) |
| `pmod_scaling` | `'raw'` | `'raw'`, `'zscore_cond'` (within condition) or `'zscore_run'` (across the modulated conditions of a run). See [Scaling](#scaling) |

### `LaBGAS_options.display`

Plotting, and thresholding/masking of the first-level maps **for display only** — these
never affect the fitted model.

| Field | Default | Meaning |
|---|---|---|
| `plotdesign` | `true` | Save per-run design plots. Turning it off saves time; not recommended |
| `plotmontages` | `true` | Save thresholded montages of the contrast maps in the report. Turning it off saves a lot of time; not recommended |
| `input_threshold` | `0.005` | p-value or raw-value range, depending on `thresh_type` |
| `thresh_type` | `'unc'` | One of `'fdr'`, `'bfr'`, `'unc'`, `'extent'`/`'cluster_extent'`, `'raw-between'`, `'raw-outside'` — passed straight to CANlab's `statistic_image.threshold` |
| `k` | `25` | Cluster extent threshold, in voxels |
| `mask` | `which('gm_mask_canlab2023_coarse_fmriprep20_0_20.nii')` | Image to mask the displayed maps with |

## The `DSGN` structure

`DSGN` is **CANlab's** structure, not LaBGAS's, and it is documented properly upstream.
Rather than duplicating that here, use these:

| Source | How to read it | What it gives |
|---|---|---|
| [`canlab_glm_dsgninfo.txt`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/canlab_glm_dsgninfo.txt) | `canlab_glm_subject_levels('dsgninfo')` | **The authoritative field-by-field reference** — every required and optional field, its default, and an example |
| [`canlab_glm_README.txt`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/canlab_glm_README.txt) | `canlab_glm_subject_levels('README')` | Overview of the `canlab_glm_*` family and what must exist before you run it |
| [`canlab_glm_example_DSGN_setup.txt`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/canlab_glm_example_DSGN_setup.txt) | — | Worked example, including the flexible contrast-specification syntax |
| [`promptDSGN.m`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/promptDSGN.m) | `promptDSGN` | Michael Sun's interactive `DSGN` builder — the easiest way to start a new model |
| [`canlab_spm_contrast_job_luka.m`](https://github.com/canlab/CanlabPrivate) (CanlabPrivate) | `help canlab_spm_contrast_job_luka` | Contrast specification in detail |

Further background: CANlab's [first-level SPM12
tutorial](https://canlab.github.io/_pages/tutorials/html/first_level_spm12.html), and the
`CANlabReposGuide_Hackpad.pdf` in the LaBGAS [Google
Drive](https://drive.google.com/drive/folders/1-M5UvibmsWXVCIrR31-qJNu506pDA_0t).

### Where LaBGAS deviates from CANlab/SPM defaults

| Field | LaBGAS value | Why |
|---|---|---|
| `hpf` | `180` | SPM's default is 128 s. CANlab uses 180 s because responses to sustained stimuli (pain, food) last long, and variance is lost at shorter filter lengths |
| `ar1` | left off (SPM default is `true`) | Tor Wager's recommendation: the AR(1) algorithm pools across the whole brain and behaves poorly in some situations. Less concerning when the endpoint is a group analysis |
| `fmri_t` / `fmri_t0` | number of slices / middle slice | Set for multiband acquisition **with** slice timing correction. SPM's and CANlab's defaults (16 / 1) are appropriate for multiband *without* slice timing |
| `notimemod` | `true` | No linear time modulation of conditions |
| `regmatching` | `'regexp'` | Contrasts are matched by regular expression against the beta names in `SPM.Vbeta.descrip` — see below |

### The contrast-matching idiom

With `DSGN.regmatching = 'regexp'`, each contrast is written as a regular expression
matched against beta regressor names. The idiom used throughout the shipped example:

```matlab
DSGN.contrasts{c} = {{'.*sucrose{1}\s[^x]'}};   % unmodulated regressor only
DSGN.contrasts{c} = {{'.*liking_sucrose'}};     % modulated regressor only
```

`\s[^x]` matches a single whitespace *not* followed by `x`, which selects the unmodulated
regressor `sucrose *bf(1)` and excludes the modulated `sucrose xliking_sucrose^1*bf(1)`
(CANlab appends a space to every condition name). A two-element cell array gives a
difference contrast, weighted `[1 -1]`.

In a design with parametric modulators a bare `'.*sucrose.*'` matches **both** regressors,
so the contrast silently sums the unmodulated and modulated betas. The same happens when a
modulator's name contains another condition's name, e.g. a modulator `vas_rating` and a
condition `rating`.

## Contrast order is a cross-repo contract

The second-level templates in the `CANlab_help_examples` LaBGAS fork consume this folder's
output directly, and the coupling is tighter than it looks:

- `a_set_up_paths_always_run_first.m` runs your `..._firstlevel_s1_options_dsgn_struct`
  script if `DSGN` is not in the workspace, then takes
  `[~,modelname] = fileparts(DSGN.modeldir)` and sets
  `datadir = fullfile(rootdir,'firstlevel',modelname)`. **The model directory name is the
  join key between the two repos.**
- `prep_1_set_conditions_contrasts_colors.m` sets `DAT.conditions` from
  `DSGN.contrastnames`, and locates images as
  `fullfile(datadir, DAT.subfolders{i}, DAT.functional_wildcard{i})` — in practice
  `firstlevel/<model>/sub-*/con_0001.nii`, `con_0002.nii`, …

> **The order of `DSGN.contrasts` fixes the `con_000N` numbering that second level
> hardcodes.** Inserting or reordering a contrast in `s1` silently remaps every downstream
> second-level analysis onto the wrong images — no error, just different results. If you
> change the contrast list, either append to the end, or re-check
> `DAT.functional_wildcard` and `DAT.conditions` in the second-level scripts.

## The noise model

`s2` writes one `noise_regs.mat` per run, containing a matrix `R` in the format SPM and the
CANlab GLM tools expect. By default it holds:

1. **12 head motion parameters** — the six realignment parameters and their first
   derivatives, standardized. The derivatives are recomputed from the parameters rather
   than taken from fMRIPrep. Set `movement_reg_quadratic = true` for the 24-column version
   with the quadratic terms of both, computed last so they stay orthogonal (the default
   before 2026-12-22).
   Rationale: CANlab's [first-level SPM12
   tutorial](https://canlab.github.io/_pages/tutorials/html/first_level_spm12.html).
   **Models fitted before 2026-09-10 used a wrong motion block** (first and second
   derivatives instead of parameters plus derivatives) and need refitting; whether that
   changed a study's results, and the case for dropping the quadratics, is in the
   [motion regressor audit](VALIDATION.md#motion-regressor-audit).
2. **The global CSF signal**, taken straight from fMRIPrep's `csf` confound column.
3. **Spike regressors**, per `spike_def` — either fMRIPrep's `motion_outlier` columns, or
   CANlab's Mahalanobis-distance spikes plus non-redundant DVARS spikes. Redundant spike
   columns (a volume flagged by more than one criterion) are collapsed to one.

The proportion of volumes flagged as spikes is reported per run, with a warning above
`spikes_percent_threshold`.

## Parametric modulators

Supply `DSGN.pmods` and set `LaBGAS_options.pmods`. `DSGN.pmods` has one cell per run, and
within it one cell per condition, matched **by position** to the first conditions in
`DSGN.conditions`. Each cell holds the modulator's name, or a cell array of names when
`pmod_name` lists several columns:

```matlab
LaBGAS_options.pmods.pmod_name = 'rating';
c=0; c=c+1; DSGN.pmods{c} = {'liking_sucrose' 'liking_water'};   % conditions 1 and 2 of run 1

LaBGAS_options.pmods.pmod_name = {'level','rating'};
c=0; c=c+1; DSGN.pmods{c} = {{'level','rating'}};                % two modulators on condition 1
```

These are names, not the MAT-file names CANlab's documentation describes: LaBGAS writes the
modulator values into each condition's `.mat` file.
[`functions/LaBGAScore_firstlevel_pmods.m`](functions/LaBGAScore_firstlevel_pmods.m), shared
by `s2` and both branches of `s2a`, builds them; its help text is the reference.

### What SPM does with them

`canlab_glm_subject_levels_old` passes the values to SPM, which builds, per condition,
`[ones, P1, P2, …]` and, unless orthogonalisation is off, runs it through `spm_orth`:

- **One modulator:** it is mean-centred per condition. The unmodulated regressor then models
  the response at the condition's mean modulator value, and the modulated one the slope.
- **Several modulators:** serial Gram-Schmidt, left to right. The **last** modulator keeps
  only its unique variance, so its beta is the partial effect. The **first** absorbs the
  variance it shares with the others, so its beta is the total effect. Order them
  accordingly: `{'level','rating'}` estimates the total effect of level and the effect of
  rating beyond level.
- **`pmod_ortho_off = true`:** SPM neither orthogonalises nor centres. LaBGAS then centres every
  modulator per condition itself and sets `DSGN.orth_off`, so every beta is a partial effect.
  Setting `DSGN.orth_off` by hand, without `pmod_ortho_off`, is caught and converted: SPM
  would otherwise receive uncentred values and the unmodulated regressor would model the
  response at a modulator value of zero.

SPM names the regressors `<condition> *bf(1)` (unmodulated) and
`<condition> x<name>^1*bf(1)` (modulated); the space comes from CANlab. Pick modulator names
that occur in no condition name, and see [the contrast idiom](#the-contrast-matching-idiom).

### Scaling

The scaling only changes the modulated betas: with `'zscore_*'`, the beta equals the raw beta
multiplied by the modulator's SD. With `'raw'` the beta is in response per unit (e.g. per VAS
point), and its standard error grows as the modulator's spread shrinks. Subjects whose
ratings barely vary then contribute very large, noisy betas that dominate an unweighted group
test. Z-scoring equalises that precision across subjects, at the cost of absolute units.
`'zscore_run'` keeps one unit across the modulated conditions of a run, which matters when
slopes are compared between conditions.

### Guards

`LaBGAScore_firstlevel_pmods` errors on a missing events column, on a NaN (or `n/a`)
modulator value in a modulated condition (SPM would turn the whole condition into NaN), on
`pmod_ortho_off` with `pmod_polynom > 1`, and on `'parametric_singleregressor'`. A modulator
without variance in a condition gives an all-zero regressor, so contrasts on it are not
estimable for that run: this is a warning, and
`<DSGN.modeldir>/pmod_summary.tsv` lists n, mean, SD and number of distinct values per
subject, run, condition and modulator, to base second-level exclusions on. A modulator name that
contains a condition name also warns.

Design plots for the modulated design (`design_parametric_standard_*.png`) show each
modulated condition's unmodulated and modulated regressors as SPM enters them. Background:
[Bob Spunt on parametric modulation](https://www.bobspunt.com/resources/teaching/single-subject-analysis/parametric-modulation/),
the [MRC CBU wiki](https://imaging.mrc-cbu.cam.ac.uk/imaging/ParametricModulations).
Before 2026-12-23 `pmod_ortho_off` and `pmod_type` changed only the design plot — see
[`VALIDATION.md`](VALIDATION.md#parametric-modulators).

## Single-trial models

Setting `DSGN.singletrials` (a cell per session, a logical per condition) or
`DSGN.singletrialsall = true` converts the flagged conditions into one regressor per trial.
`s2` then builds per-trial contrasts by calling
`canlab_spm_contrast_job_single_trials_lukasvo` — which lives in **CanlabPrivate**, not
CanlabCore.

These per-trial `con_*` images are what
`prep_3f_create_st_object.m` consumes in the second-level fork, feeding
the single-trial/runwise MVPA and mediation analyses.

## What lands on disk

Two trees. In the **derivatives** subdataset, per subject and run:

```
derivatives/fmriprep/sub-xx/func/
├── run-1/
│   ├── s6-*_bold.nii                     unzipped smoothed image, copied here by s2
│   ├── *_desc-confounds_timeseries.tsv   fMRIPrep confounds, copied here by s2
│   └── <modelingfilesdir>/
│       ├── noise_regs.mat                the R matrix described above
│       ├── <condition>.mat               onsets, durations, pmods per condition
│       ├── design_sub-xx_run-1.png       design matrix plot
│       └── design_<pmod_type>_sub-xx_run-1.png   modulated conditions, if any
└── run-2/ …
```

In the **firstlevel** subdataset, per subject:

```
firstlevel/<model>/
├── pmod_summary.tsv                          modulator n/mean/SD per subject x run x condition
├── sub-xx/
│   ├── SPM.mat
│   ├── beta_*.nii, con_*.nii, spmT_*.nii     con_000N order = DSGN.contrasts order
│   ├── vifs.mat                              variance inflation factors, saved by s3
│   └── diagnostics/
│       ├── LaBGAScore_firstlevel_s3_diagnose_model.html   the published report
│       └── *.png
└── provenance/
    └── sub-xx/                               one snapshot per subject, see below
        ├── *_provenance_<timestamp>.tsv
        └── *_provenance_<timestamp>.mat
```

`s2` creates all of these directories with `mkdir` if they do not exist — including
`firstlevel/` itself. **Create `firstlevel/` as a DataLad subdataset first**, as the
workflow document describes: a plain `mkdir` gives you an ordinary directory inside the
superdataset rather than a subdataset, and the imaging output then lands in the wrong place
in the DataLad hierarchy.

## Provenance

Scripts are frozen per study in the `code` subdataset, but their dependencies are not:
CanlabCore, CanlabPrivate and SPM12 are shared clones that keep moving. Which commit of
each produced a given first-level model is therefore not recoverable from the model itself.

`s2`/`s2a` close that gap by publishing the diagnostic report through
[`clean/LaBGAScore_prov_publish.m`](../clean/LaBGAScore_prov_publish.m) rather than a bare
`publish()`. You get the same report, plus:

- a **Provenance section in the HTML**, listing the commit of every dependency the run
  reached, which of them carried uncommitted local changes relevant to this script, and the
  MATLAB and SPM versions in play;
- a machine-readable `.tsv`/`.mat` copy under
  `firstlevel/<model>/provenance/<subject>/`;
- the **screen geometry, DPI and resulting figure dimensions**, with a flag on any figure
  whose size was set by the display rather than by the script.

**One snapshot per subject per model.** Unlike second level, where a script runs once per
analysis, `s3` runs once per subject — hence the per-subject subdirectory. The location
mirrors what
[`clean/LaBGAScore_prov_resolve_retrospective.m`](../clean/LaBGAScore_prov_resolve_retrospective.m)
already uses at first level: `<modeldir>/provenance/`, not the `results/notes` tree it uses
at second level, because first-level models have no `results/` directory.

`s2`/`s2a` do **not** pass `maxHeight`/`maxWidth`, matching the second-level scripts.
`LaBGAScore_prov_publish` does not set them by default either, because `publish()` applies
them by resizing the PNG on disk — detail is lost, not merely displayed smaller. Why the old
`800`/`1600` caps were dropped: [`VALIDATION.md`](VALIDATION.md#provenance-maxheightmaxwidth).

This requires **LaBGAScore itself on the MATLAB path with subfolders**, since
`prov_publish` lives in `clean/`. Full detail in
[`clean/README_provenance.md`](../clean/README_provenance.md).

## The multisession/multitask variant

Use `s1a`/`s2a` when subjects were scanned in more than one session, or performed more than
one task. What changes:

| | `s1`/`s2` | `s1a`/`s2a` |
|---|---|---|
| Sessions | one | `nr_sess`; `s2a` nests a `for ses = 1:nr_sess` loop inside the subject loop, and expects `ses-01`, `ses-02`, … under each subject |
| Tasks | one, implicit | `tasknames` lists them; `taskname` selects **one**. Image, confound and events discovery is filtered by it |
| Run dir names | `rundirnames = {'run-1',…}` | append the task, e.g. `{'run-1_FID','run-2_FID'}` |
| `DSGN.funcnames` | one entry per run | one entry per session × run, with the session and task in the wildcard |

**One task per run of the script, one model per task.** To analyse a second task, change
`taskname`, point `DSGN.modeldir` and `DSGN.modelingfilesdir` at a different model
directory, and run again.

## `functions/`

| Function | Role |
|---|---|
| `canlab_glm_subject_levels_old.m`, `canlab_glm_subject_levels_run1subject_old.m` | Vendored copies of older CANlab functions, called by `s2`/`s2a` |
| [`LaBGAScore_firstlevel_pmods.m`](functions/LaBGAScore_firstlevel_pmods.m) | Builds one run's parametric modulators as they will enter SPM, with the guards above; called by `s2`/`s2a` |
| [`LaBGAScore_firstlevel_match_conditions.m`](functions/LaBGAScore_firstlevel_match_conditions.m) | Maps trial types onto conditions (a condition collects every trial type its name contains) and errors when a trial matches two conditions; called by `s2`/`s2a` |
| [`LaBGAScore_firstlevel_plot_pmods.m`](functions/LaBGAScore_firstlevel_plot_pmods.m) | Design plot of the modulated conditions; called by `s2`/`s2a` |
| [`LaBGAScore_firstlevel_find_events.m`](functions/LaBGAScore_firstlevel_find_events.m) | Resolves one run's `events.tsv` by BIDS inheritance (run-specific file first, then up to the dataset root); called by `s2`/`s2a` and the motion diagnostic |
| [`LaBGAScore_firstlevel_task_motion_diagnostics.m`](functions/LaBGAScore_firstlevel_task_motion_diagnostics.m) | Is head motion task-locked, consistently across subjects, and how far can it displace each contrast? |
| [`LaBGAScore_firstlevel_refit_motion_comparison.m`](functions/LaBGAScore_firstlevel_refit_motion_comparison.m) | Does an already-fitted model need refitting with corrected motion regressors? |

`s2`/`s2a` call the `_old` version deliberately. The current
[`canlab_glm_subject_levels.m`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/canlab_glm_subject_levels.m)
changed how missing onset and duration files are handled, and errors out on the way these
scripts write them ([`s2:834`](LaBGAScore_firstlevel_s2_fit_model.m#L834)). Keep the call
pointed at the vendored copy unless you have re-tested against the current upstream one.

### The two motion tools

Written for the [motion regressor audit](VALIDATION.md#motion-regressor-audit); usable on
any study.

**`LaBGAScore_firstlevel_task_motion_diagnostics`** — reads only the fMRIPrep confound
files and the BIDS events files, so it runs in seconds and needs no `SPM.mat` and no
betas. Reports, per condition, the correlation between the convolved regressor and
framewise displacement plus a one-sample *t* across subjects (the consistency test), and
per contrast a leakage bound: how far a motion artifact can displace that contrast, in
units of its own standard error, per unit ratio of artifact to residual noise. Only a
motion-task coupling that is **consistent in sign across subjects** can bias a group map;
an inconsistent one costs power. Look at this first for any study.

```matlab
[T,G] = LaBGAScore_firstlevel_task_motion_diagnostics(BIDSdir, fullfile(derivdir,'fmriprep'), ...
    'dsgn', DSGN, 'tr', DSGN.tr, 'hpf', DSGN.hpf, ...
    'quadratic', LaBGAS_options.movement_reg_quadratic, 'task', '<label>')
```

**`LaBGAScore_firstlevel_refit_motion_comparison`** — settles empirically what the bound
can only bracket, by refitting each subject's model from its own `SPM.mat`, changing only
the motion block:

- **A** exactly as fitted, **B** the corrected expansion, **C** B without the quadratic
  terms
- everything else held identical, so differences are attributable to the motion columns
  alone
- `r_A_vs_original` validates the rebuild: it must be > 0.999 or nothing else in the
  table means anything

```matlab
OUT = LaBGAScore_firstlevel_refit_motion_comparison(DSGN.modeldir, 'nmotion', 24)
OUT = LaBGAScore_firstlevel_refit_motion_comparison(DSGN.modeldir, 'nmotion', 24, 'variants', {'C'})
```

A and B run by default, because the question the tool exists for is whether an
already-fitted model needs re-running. C is opt-in, and answers the separate question of
which corrected model to re-run *with*; it is ignored when the existing model has 12
motion columns, where B and C coincide.

`nmotion` describes the **existing** model, not the variants. Datasets are left clean:
unzipped images are removed on exit, the output tree self-ignores, and the working
directory is restored.

## Dependencies

| Dependency | Needed for | Note |
|---|---|---|
| [SPM12](https://www.fil.ion.ucl.ac.uk/spm/software/spm12/) | everything | On the MATLAB path **without** subdirectories |
| [CanlabCore](https://github.com/canlab/CanlabCore) | `canlab_glm_*`, `onsets2fmridesign`, `scn_spm_design_check`, `scn_session_spike_id`, `statistic_image`, `fmri_mask_image`, `canlab_results_fmridisplay` | `s2` clones it into `githubrootdir` if absent |
| [CanlabPrivate](https://github.com/canlab/CanlabPrivate) | `canlab_spm_contrast_job_luka`, `canlab_spm_contrast_job_single_trials_lukasvo` | Access-restricted. `s2` clones it if absent, which fails without access — needed for contrast generation |
| [LaBGAScore](https://github.com/labgas/LaBGAScore) itself, **with subfolders** | `prep/LaBGAScore_prep_s0_define_directories.m`, and `clean/LaBGAScore_prov_publish.m` for the diagnostic report | Not auto-added; `addpath(genpath(...))` it yourself |
| fMRIPrep output | confounds, preprocessed BOLD | Produced upstream of this repo |
| `events.tsv` files | onsets, durations, modulators | Written by `prep/LaBGAScore_prep_s1_write_events_tsv*.m` |

`s2` shells out to `git clone` for the two CANlab repos when it does not find them under
`githubrootdir` and adds them to the path with `addpath(genpath(...))`. It is not a
side-effect-free script.

## Known limitations

- **`githubrootdir` is hardcoded** to `/data/master_github_repos` in `s1`/`s1a` and
  `prep_s0`. Change it if your clones live elsewhere.
- **Figure sizing is shared with second level.** The design plots in `s2`/`s2a` and the
  montages in `s3` are sized by
  [`plugin_set_figure_size`](../figures/plugin_set_figure_size.m) (LaBGAScore `figures/`),
  the same helper the second-level templates use, to a 12 × 7.5 inch canvas. Montage titles
  are scaled by the same helper (`titlescale`, default 2/3). Do not bring back
  `WindowState 'maximized'`: it is a no-op without a window manager, i.e. headless (see
  [`VALIDATION.md`](VALIDATION.md#known-limitations-figure-sizing)).
- **Report figures depend on how you run the script.** Headless — the default — `publish()`
  *prints* figures, so no display setting affects them and their size is not capped by any
  screen. Run interactively in X2go only for higher-resolution figures (72 dpi headless
  against 96–144); there `publish()` *captures* figures from the screen, so session geometry
  and DPI decide how they come out, `clean/LaBGAScore_check_display.m` tells you whether your
  session can produce a full-size figure, and the recommended settings per screen are in
  section 2 of [`LaBGAS_fMRI_analysis_workflow.md`](../LaBGAS_fMRI_analysis_workflow.md).
  Every report records the screen geometry, DPI and resulting figure dimensions — see
  [Provenance](#provenance).
- **No tests.** Static analysis over this folder only, from the MATLAB prompt:
  ```
  addpath(genpath('..')); LaBGAScore_check_all_scripts(pwd)
  ```
  `checkcode` catches parse errors but not undefined variables, missing functions, or wrong
  indexing — the defect classes that actually occur here. Read the code path.
- **Study copies older than 2026-12-23** ignore `pmod_ortho_off` and `pmod_type` in the fit,
  and pass NaN modulator values to SPM — see
  [`VALIDATION.md`](VALIDATION.md#parametric-modulators). Models with one modulator per
  condition and default options are fitted correctly.
- **Study copies older than 2026-09-02** can fail to run (parametric modulators in `s2`,
  `subjs2analyze` in `s2a`) — see [`VALIDATION.md`](VALIDATION.md#known-limitations-defects-fixed-on-2026-09-02).
