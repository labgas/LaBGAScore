# firstlevel — validation, audits and defect history

The evidence behind the defaults and rules in this folder's two guides: the task-fMRI
chain in [`README.md`](README.md) and the phMRI chain in [`README_phMRI.md`](README_phMRI.md).
It holds the motion-regressor audit, end-to-end verifications, and the defect histories
that decide whether an older study copy needs rerunning. Every number here is a **dated
measurement** on a named dataset; re-derive it before relying on it for a different
design. How to run the scripts is in the READMEs, not here.

## Contents

- [Task-fMRI chain](#task-fmri-chain)
  - [The scripts: drift of study copies](#the-scripts-drift-of-study-copies)
  - [Provenance: `maxHeight`/`maxWidth`](#provenance-maxheightmaxwidth)
  - [Known limitations: figure sizing](#known-limitations-figure-sizing)
  - [Known limitations: defects fixed on 2026-09-02](#known-limitations-defects-fixed-on-2026-09-02)
  - [Parametric modulators](#parametric-modulators)
  - [Parallel sessions: shared working directory](#parallel-sessions-shared-working-directory)
- [Motion regressor audit](#motion-regressor-audit)
  - [What was found](#what-was-found)
  - [How much it matters, in principle](#how-much-it-matters-in-principle)
  - [Results per study](#results-per-study)
  - [Verdicts](#verdicts)
  - [What is settled and what is not](#what-is-settled-and-what-is-not)
  - [Repository state](#repository-state)
  - [Re-analysis status](#re-analysis-status)
- [phMRI chain](#phmri-chain)
  - [The `sessions` field: behaviour before v1.3](#the-sessions-field-behaviour-before-v13)
  - [Verified end to end on 2026-10-30](#verified-end-to-end-on-2026-10-30)
  - [Results predating 2026-10-30](#results-predating-2026-10-30)
  - [Results predating 2026-09-02](#results-predating-2026-09-02)

## Task-fMRI chain

Supports [`README.md`](README.md).

### The scripts: drift of study copies

Behind the rule [build these from the repo, not from another study's
copies](README.md#the-scripts). Measured 2026-10-01, one study's second-level copies
were 66-628 lines behind the current templates, two of them
`core_scripts_to_run_without_modifying` missing more than half their current content
plus two upstream fixes.

### Provenance: `maxHeight`/`maxWidth`

Behind [Provenance](README.md#provenance). `s2`/`s2a` used to pass `maxHeight`/`maxWidth`
as `800`/`1600`. That became inert once the figures were sized by
`plugin_set_figure_size` (12 × 7.5 in is 864 × 540 px, well inside those caps), and
leaving them in would only have silently downsampled a larger figure someone set later.

### Known limitations: figure sizing

Behind [Known limitations](README.md#known-limitations). `plugin_set_figure_size`
replaced `WindowState 'maximized'`, which is a **no-op without a window manager**:
headless — now the default way to run these scripts — the figure simply stayed at
MATLAB's default 560 × 420, so panels came out cramped and point-based fonts rendered
relatively too large. Montage titles used to carry an explicit 18 pt; scaling them with
`titlescale` (default 2/3) is what the second-level reports settled on.

### Known limitations: defects fixed on 2026-09-02

Two defects affected whether a model ran at all: designs with parametric modulators
errored in the single-session path, and under `LaBGAS_options.subjs2analyze` the `s2a`
subject loop either fit nothing or errored.

### Parametric modulators

Behind [Parametric modulators](README.md#parametric-modulators). Audited 2026-12-23, ahead
of the first study to rely on modulators heavily (eBPT model_3, ratings on inflation
trials). The code path was traced from `s2`/`s2a` through `canlab_glm_subject_levels_old` and
`canlab_spm_fmri_model_job` into SPM12 r7771's `spm_get_ons`.

**What was wrong until 2026-12-23**

- **`pmod_ortho_off` changed nothing in the fit.** It wrote an `orth` field into the
  condition `.mat` files, which the CANlab loader does not read. The switch CANlab does read,
  `DSGN.orth_off`, was never set, and the per-condition demeaned values the option promised
  went only into the design plot. Setting `DSGN.orth_off` by hand would have been worse:
  with `orth = 0`, `spm_get_ons` does not centre, so SPM would have received the raw values.
- **`pmod_type = 'parametric_singleregressor'` changed nothing in the fit.** SPM always
  models the unmodulated regressor next to the modulated one; the option only switched the
  design plot.
- **No guards.** A NaN modulator value went to SPM, where `spm_orth` turns the whole
  condition, its unmodulated regressor included, into NaN. A modulator without variance in a
  condition became an all-zero regressor without a message. A missing events column gave an
  unrelated "unrecognized table variable" error.
- **Three diverging copies** of the block (`s2`, and both branches of `s2a`). The multisession
  branch labelled its `'parametric_singleregressor'` plot with `DSGN.pmods{run}` instead of
  `DSGN.pmods{run_idx_DSGN}`, and `s2` and `s2a` matched conditions differently for the
  plotted means.
- **One modulator per condition only**, because `pmod_name` took one column.
- **`LaBGAScore_firstlevel_refit_motion_comparison` hard-coded `orth = 1`** when rebuilding a
  fitted model, which would have refit an `orth_off` model differently and attributed the
  difference to motion.

**Who is affected.** Nobody, as far as fitted models go. On 2026-12-23 one lab model used
modulators (erythritol 4a `model_1_conds_pmods`), with the defaults: one modulator per
condition, orthogonalisation on, `parametric_standard`. That model is fitted correctly,
because SPM's default orthogonalisation of a single modulator is exactly per-condition
centring. No study set `pmod_ortho_off = true`, `'parametric_singleregressor'` or
`DSGN.orth_off`.

**What changed.** The block moved into `functions/LaBGAScore_firstlevel_pmods.m` (v1.0), used
by all three paths. `pmod_ortho_off` now centres and sets `DSGN.orth_off`;
`'parametric_singleregressor'` errors; `pmod_name` takes several columns; `pmod_scaling` is
new; the guards above error or warn; and `pmod_summary.tsv` records each modulator's spread.
`functions/LaBGAScore_firstlevel_match_conditions.m` now errors when a trial type matches two
conditions within a run, which both onsets and modulators would have counted twice. A scan of
all 33 lab first-level models (every `DSGN.conditions` line against every trial type in the
study's events files) found no such case, so no existing model trips it.

**Verified on 2026-12-23**, headless, on fake images (4 × 4 × 4 voxels, 300 volumes)
through the real `canlab_glm_subject_levels_old` → SPM path, 25 checks:

- raw values reach SPM unchanged, and are centred by SPM's orthogonalisation;
- one modulator, orthogonalisation on with raw values versus off with the helper's centred
  values: identical design matrices (max |ΔX| = 3.6e-15), and `SPM.Sess.U.orth` is 1 and 0
  respectively, so `DSGN.orth_off` reaches SPM;
- regressor names `<condition> x<name>^1*bf(1)`; a contrast `'.*xrating\^1'` weights only the
  modulated regressors, and is estimated;
- two modulators on one condition enter in the given order, serially orthogonal and centred;
- `zscore_cond` and `zscore_run` give mean 0 and SD 1 within condition and across conditions;
- each guard raises its own error identifier; NaN in an unmodulated condition is accepted;
  a modulator without variance warns and gives an all-zero regressor; a modulator name
  containing a condition name (`vas_rating`, `rating`) warns;
- a condition named `A_B` still collects trial types `A` and `B`; an empty trial type
  matches nothing;
- `pmod_summary.tsv` keeps one row per subject, run, condition and modulator when a subject
  is re-run.

End to end on real data: eBPT model_3a (2026-12-23), one inflation condition with
z-scored VAS as modulator, 193 subjects. Regressor names, contrast weights, z-scoring and
orthogonalisation were checked in the fitted SPM.mat files. A modulator without variance
makes SPM's contrast manager reject the subject's whole contrast batch, so no con images
are written at all; the eBPT model_3 s2 copies therefore skip such subjects and log them.

### Parallel sessions: shared working directory

**What was wrong.** `canlab_glm_subject_levels_old` names its log, and the working
directory `wd` that holds the subject's `env_0001.mat`, after the start time (to the second)
plus `randi(1000000)`. Every fresh MATLAB session starts from the same random seed, so the
n-th call draws the same number in every session. Two sessions that start fitting their
n-th subject in the same second therefore share `wd`. The later `save` of `env_0001.mat`
wins, and both sessions fit that subject: the other subject is never fitted. The second
session to reach model specification then finds an `SPM.mat` and SPM asks whether to
overwrite it. Without a display nobody can answer, and that session hangs.

**Who is affected.** Only first levels run as several MATLAB sessions into one model
directory at once. Single-session runs, the normal set-up, cannot collide. eBPT model_2
(six sessions, 2026-12-22): no duplicate log names in any chunk log, so it is clean. eBPT
model_3a (eight sessions, 2026-12-23): one collision (sub-1277 not fitted, sub-9004 fitted
by the other session, whose own session then hung); both subjects were refitted.

**What changed.** The name now also carries the MATLAB process id
(`feature('getpid')`), which differs between sessions running at the same time.

**How to check an earlier parallel run.** Look for the same `Writing to logfile:` line in
two sessions' output, or for the same `subject_levels_*` name twice in
`<modeldir>/canlab_glm_logs`. A subject directory without `SPM.mat` after a run, or a
session still running long after the others, are the symptoms.

## Motion regressor audit

Audit of the first-level motion regressors, begun 2026-09-03 (moved here from
`README_motion_regressor_audit.md` on 2026-12-22). Supports
[The noise model](README.md#the-noise-model). The tools it used are documented in
[`functions/`](README.md#functions).

The short version: until 2026-09-10 the first-level motion regressors were not what the
script headers said they were. Whether that matters depends entirely on the study, and of
the three checked, one needed a re-analysis, one did not, and one is unaffected.

For the study that does — discoverie — the single-subject con images move a great deal,
and on the primary contrast that movement is **removed bias rather than added noise**. The
model to re-run it with is **variant C**: the corrected motion expansion without the
quadratic terms.

### What was found

While writing [`README.md`](README.md) and [`README_phMRI.md`](README_phMRI.md), reading
the scripts end to end surfaced a set of defects. Most were fixed on `main`; one was held
back on the `firstlevel-fixes` branch pending this audit (merged 2026-09-10; the branch is
now the tag `firstlevel-fixes-review`).

In `s2_fit_model`, `s2a_fit_model_multisess_multitask` (twice) and `s1b_fit_phMRI_model`,
the motion block read:

```matlab
zscore = @(x) zscore(x);                      % defined
Rmotionzscore = varfun(deriv, Rmotionderiv);  % but never used - deriv again
```

The wrapper was defined and then not called, so the step that should z-score applied
`gradient` a second time. The model therefore contained the **first and second
derivatives** of the realignment parameters, where the headers describe "six directions
and their derivatives, z-scored", and where the CANlab/Friston 24-parameter model expects
the parameters themselves plus their derivatives.

Measured on a real confound file: the first output column is bit-identical to
`gradient(trans_x)` and correlates **−0.010** with `trans_x`; under the fix it has mean 0,
SD 1 and correlates **1.000** with it. The two 12-column blocks share about **64%** of
their variance, so the model is not missing the information entirely, but it is
regressing out a substantially different subspace. The sustained-displacement directions
are the ones absent, and the 180 s high-pass filter does not recover them (subspace
overlap 0.54 raw, 0.58 after filtering).

### How much it matters, in principle

Simulations on synthetic data with a known answer, before any real data was touched. The
estimator is not biased by the wrong parameterisation as such:

| Regime | Bias in β | SD of β | Group false-positive rate |
|---|---|---|---|
| Motion independent of task | ~0 | 0.058 → 0.167 | unaffected |
| Task-locked, artifact direction random across subjects | ~0 | 0.066 → 0.128 | unaffected |
| Task-locked, artifact **consistent** across subjects | 0 → +0.024 | — | 4.3% → **23.7%** |

The first two regimes cost power and nothing else: the extra scatter lands in the
between-subject variance and group inference stays valid. Only the third biases a group
map, and it requires the motion to be both task-locked **and** pushed the same way in most
subjects.

That distinction is what `LaBGAScore_firstlevel_task_motion_diagnostics` measures, and it
is the thing to look at first for any study.

### Results per study

#### proj_erythritol_4b — 30 subjects, 172 runs, 12 motion columns, HPF 180

| Condition | mean r(task, FD) | t across subjects | exposure |
|---|---|---|---|
| four taste conditions | −0.038 to −0.044 | −5.4 to −7.7 | ~0.09 |
| water | −0.042 | −7.7 | 0.087 |
| `swallow_rinse` | **+0.237** | **+10.6** | 0.246 |

Leakage 0.147–0.174, worst subject 0.26. Consistent but small, and negative: participants
are stiller while the solution is in the mouth, with the movement parked in
`swallow_rinse`, which is modelled as a condition and absorbs it.

#### proj_discoverie — MIST, 4 runs, 24 motion columns, HPF 300

| Condition | mean r(task, FD) | t across subjects | exposure |
|---|---|---|---|
| stress | **+0.081** | **+5.86** | **0.619** |
| control | **−0.077** | **−9.41** | **0.505** |

Leakage: stress 0.589, control 0.526, **stress vs control 0.617** — the differential
contrast is the *worst*, because the two conditions' artifacts have opposite sign and
therefore add rather than cancel.

Refit on four subjects, `r_A_vs_original = 1` and `maxdiff = 0` throughout:

| Subject | r(A,B) for stress vs control | median diff | voxels flipping p<.001 |
|---|---|---|---|
| KUL023 | 0.661 | 2.43 SE | 40% |
| CFS0001 | 0.653 | 1.81 SE | 27% |
| CFS0031 | 0.644 | 2.97 SE | 47% |
| CFS0036 | 0.690 | 1.78 SE | 29% |

Implied artifact-to-noise ratio 2.9–4.8, stable across contrasts, so the bound and the
refit agree. The extra collinearity B introduces is confined to the task regressors — the
*nuisance* VIF maxima are comparable in both (144 in A, 129 in B) — which is the signature
of the confound being modelled rather than of a broken design.

**Two VIF definitions are in play, and their levels are not comparable.**
`scn_spm_design_check` with `'events_only'` scores the task regressors in a reduced design
and gives A 2.09–2.29 against B 7.22–8.76. The refit tool scores them in the full
unfiltered design and gives A 5.2–6.7 against B 13.2–20.6. The *ratios* agree at about 3×
in both. Compare ratios across the two sources, never absolute levels.

##### Variant C — dropping the quadratics

Three subjects, all VIFs from the projection-based computation:

| Subject | contrast | r(A,B) | r(A,C) | r(B,C) | medabs AB → AC | vif_A | vif_B | vif_C |
|---|---|---|---|---|---|---|---|---|
| CFS0001 | stress vs control | 0.653 | 0.655 | 0.944 | 1.81 → 1.80 | 5.32 | 17.66 | 13.35 |
| CFS0031 | stress vs control | 0.644 | 0.696 | 0.948 | 2.97 → 2.86 | 6.72 | 20.62 | 11.92 |
| CFS0036 | stress vs control | 0.690 | 0.713 | 0.969 | 1.78 → 1.71 | 5.20 | 13.20 | 11.19 |

C keeps essentially all of the correction — `r_B_vs_C` 0.86–0.98 across all nine rows — at
about three-quarters of B's task VIF, and with 12 fewer nuisance columns per session, so
~48 more residual degrees of freedom over four runs. It does not return to A's
conditioning on `stress` (~2× `vif_A`), because the collinearity is carried by the linear
position terms, which are the whole point of the correction; on `control` it comes close
(1.1–1.6× `vif_A`).

**C is the model to use for the re-analysis**, and it is what erythritol already uses
(`12hmp`).

##### The primary contrast's displacement is bias, not added variance

The A→C displacement is smaller than A→B throughout, which is what dropping 12 collinear
columns should do. But *how much* smaller answers the question of how much of the A-to-B
displacement is removed bias and how much is added noise:

| Contrast | medabs A→B | medabs A→C | shrinkage |
|---|---|---|---|
| `stress` | 1.62 / 3.46 / 2.00 | 1.59 / 3.12 / 1.76 | 2–12% |
| `control` | 1.04 / 1.85 / 1.33 | 0.91 / 1.62 / 1.05 | 12–21% |
| **`stress vs control`** | 1.81 / 2.97 / 1.78 | 1.80 / 2.86 / 1.71 | **0.5–4%** |

C carries a third less collinearity than B, so any part of the A→B displacement that was
inflated noise should shrink with it. On the simple effects it does, by 10–20%. On the
**primary differential contrast it does not** — 0.5–4%, and `r_A_vs_C`
(0.655/0.696/0.713) is no higher than `r_A_vs_B` (0.653/0.644/0.690).

The quadratics' added noise is largely common to the two conditions and cancels in the
difference, while the artifact has opposite sign in stress and control and therefore
adds. So for `stress vs control` the con images move because the artifact is being
removed, not because the corrected model is noisier. That is the contrast the study's
conclusions rest on, and it is the one where the displacement is real.

#### proj_thc — 13 subjects, 26 runs, two sessions, food images

| Condition | mean r(task, FD) | t across subjects | exposure |
|---|---|---|---|
| thc high / low / neutral | +0.012 / +0.047 / −0.023 | 0.70 / 1.65 / −1.44 | 0.16 / 0.21 / 0.14 |
| pla high / low / neutral | +0.040 / +0.037 / −0.031 | 1.20 / 1.83 / −1.73 | 0.18 / 0.21 / 0.17 |

Leakage 0.214–0.286 across all twelve within-session contrasts, tightly clustered.
Nothing reaches uncorrected significance; smallest p is 0.092.

The Fisher-z between-subject SD is about 0.103 against erythritol's 0.028, so the
coupling is genuinely inconsistent in direction rather than merely undersampled — the
point estimates are the same size as erythritol's, which reached |t| = 7.7 at n = 30.

Matched thc/placebo pairs share sign in all three cases, so the artifact largely
**cancels** in a drug-versus-placebo difference. Those cross-session contrasts come back
`NaN` from the diagnostic, which works one run at a time; only the refit can score them.

### Verdicts

| Study | Pattern | Action |
|---|---|---|
| **discoverie** | consistent **and** large; refit moves the primary contrast to r = 0.66 with ~36% of voxels flipping, and that movement is bias rather than added noise | Refit all subjects with **variant C**, rerun the group analysis. Hold claims about `stress vs control` until the group maps exist |
| **erythritol_4b** | consistent but small | No re-analysis indicated. Differential contrasts safest |
| **proj_thc** | inconsistent, moderate leakage | Nothing to correct. Expected cost is lost power, not a wrong answer. Cross-session contrasts likely safest of all |

Why discoverie and not the others: MIST has no motion-absorbing nuisance condition
(erythritol's `swallow_rinse` does that job), its long blocks put task variance at low
frequency where the missing subspace also lives, HPF 300 retains that band, and 24 motion
columns make the missing subspace larger.

### What is settled and what is not

**Settled.** The defect is real and its mechanism is understood. The diagnostic and the
refit agree on discoverie. The refit rebuild is faithful (`r_A_vs_original = 1` in every
subject and contrast tested). erythritol and proj_thc do not need re-analysis. **Variant C
is the corrected model to use**: it reproduces B (`r_B_vs_C` 0.86–0.98) at ~75% of B's
task VIF and 12 fewer nuisance columns per session. And for the **primary contrast the
displacement is bias rather than added variance** — it survives the drop in collinearity
from B to C essentially unchanged (0.5–4%), where the simple effects shrink 10–20%.

**Not settled** (as of the audit, 2026-09-03):

- **discoverie's group maps.** Single-subject con images move a great deal; whether the
  group conclusions change could only be answered at group level. That comparison was
  since run (second level `model_3a` on the variant-B refit `model_2_basic`, against the
  published `model_3`) and is recorded outside this repo in the 2026-09-04 working note
  `~/README_motion_refit_phase5.md` on the lab server.
- **The bias/variance split is resolved for `stress vs control` only.** On the simple
  effects a tenth to a fifth of the A→B displacement is inflated noise, and the residue is
  bounded from one direction only: B's stress SE is ~1.9× A's, C's is lower but still
  above A's. Only the group level separates them fully — bias moves the mean, variance
  inflates the SE.
- **Whether the `sub-CFS*` subjects are a discoverie cohort or a separate `proj_cfs`**
  was never confirmed. It changes whether the refit covers one study or two.
- **proj_cfs, if separate, has not been assessed at all** with the diagnostic.

### Repository state

**The fix is on `main`, merged 2026-09-10.** The `firstlevel-fixes` branch has served its
purpose; on 2026-11-30 it was deleted and replaced by a tag.

| Ref | Contents |
|---|---|
| `main` (branch) | everything: the two READMEs, both audit tools, and the four `varfun(deriv,…)` → `varfun(zscore,…)` lines |
| `firstlevel-fixes-review` (tag, `d066118`) | the former `firstlevel-fixes` branch tip, merged into `main`; kept only as the record of how the fix was reviewed |

`CANlab_help_examples` `master` carries a pointer to the first-level guides.

The branch was deliberately minimal so it could be reviewed as a single decision. By the
time it was merged, its other two commits — re-runnability, BIDS inheritance for
`events.tsv`, and the `rund_idx_DSGN` typo — had already been applied to `main`
independently while refitting proj_moodbugs, proj_discoverie and proj_cfs, so the merge
changed **exactly those four lines and nothing else**.

**Everything fitted before 2026-09-10 used the wrong motion block**, including every model
in [Results per study](#results-per-study). The team decided on 2026-09-10 to regenerate
all results with the corrected regressors.

**Note on variant.** Merging gave model **B** — parameters alongside their derivatives.
The quadratics remain a separate switch (`LaBGAS_options.movement_reg_quadratic`), so a
study following the **C** verdict must turn that off as well.

### Re-analysis status

Done:

1. **The fix was merged into `main` on 2026-09-10.** Everything fitted from then on uses
   the corrected motion block.
2. **Results regenerated**, as agreed by the team on 2026-09-10: proj_moodbugs_wp2
   (`model_2_basic`, and `model_3_basic` with HPF 300), proj_discoverie (`model_2_basic`,
   158 subjects), proj_cfs (`model_2_basic`, 134 subjects), proj_erythritol_phMRI
   (`model_2_basic`, 20 subjects, 2026-10-30: 24 motion columns + spikes + CSF, with the
   phMRI chain's own fixes, see [phMRI chain](#phmri-chain)). Second level rerun as
   `model_1a`/`model_1b` (moodbugs), `model_3a` (discoverie) and `model_1a` (cfs). These
   refits used **B**, not C.

Open:

3. **Compare group maps, not single-subject con images** — that is the only level at which
   bias and added variance separate. For discoverie, see the note under
   [What is settled and what is not](#what-is-settled-and-what-is-not).
4. **Confirm the CFS cohort question**, and run the diagnostic on `proj_cfs` if it is a
   separate study.
5. Only then consider what, if anything, needs communicating externally about discoverie.

## phMRI chain

Supports [`README_phMRI.md`](README_phMRI.md).

### The `sessions` field: behaviour before v1.3

Behind [the spelling table](README_phMRI.md#the-sessions-field-is-spelled-three-different-ways).
Before v1.3 (`s2b`) and v2.3/v1.3 (`s3b`/`s3c`), a `sessions` mismatch matched nothing and
the affected contrasts were silently skipped (`s2b`) or filled with `NaN` (`s3b`/`s3c`).

### Verified end to end on 2026-10-30

On real data: proj_erythritol_phMRI `model_2_basic`, 20 subjects, 57 runs, 3 subjects with
a missing session. The checks were:

- Every t-, F- and covariate contrast weight against `SPM.xX.name`.
- Spike column counts against fMRIPrep's `motion_outlier` columns (0–113 per run).
- Covariate contrast counts and weight values against an independent recomputation from
  the covariate file.
- `s3b`/`s3c` table sizes and NaN patterns.

Each subject was fitted in its own MATLAB process, 4 in parallel; see "Memory, and
running subjects in parallel" in
[`LaBGAS_fMRI_analysis_workflow.md`](../LaBGAS_fMRI_analysis_workflow.md) before doing
the same.

### Results predating 2026-10-30

Fixed in v1.3 of `s1b`/`s2b` and v2.3/v1.3 of `s3b`/`s3c`:

- `s1b` did not drop a missing session's (empty) noise regressors from the contrast
  weights. In a subject **missing an earlier session**, every t- and F-contrast was
  offset: in proj_erythritol_phMRI `model_1_basic`, sub-001 (no ses-1) had
  `erythritol_water_bin_<a>` = erythritol bin a − `trans_x`. Subjects missing only the
  last session were unaffected.
- `s3b`/`s3c` interpolated covariates for session *positions* rather than for the sessions
  present, so a subject missing an earlier session got the missing session's covariates on
  the next one: NaN, or the wrong condition's values.
- `s1b` ran nothing at all for a subject with a single session (a `continue` before
  `spm_jobman`), contrary to its own warning.
- The template had spikes on while `README_phMRI.md` said they were off. Check which one a
  study copy actually ran before describing its noise model.

### Results predating 2026-09-02

That revision fixed: `s2b`'s contrast loop, which started at subject index 3 and so
silently skipped the first two included subjects; `s3c`'s results table, which errored
outright unless exactly five neurotransmitter maps were selected; a `secondlevel`
directory check that tested the `firstlevel` directory instead, so `mkdir` created
`secondlevel/` outside DataLad; a subject count taken from the derivatives list rather
than the first-level list; and an `fprintf` typo that turned a "no noise files" warning
into an error.
