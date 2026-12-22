# ENet_neuroimaging_pipeline — User Guide

## Overview

`ENet_neuroimaging_pipeline` implements a robust **Elastic Net regularized
classification** pipeline for neuroimaging feature matrices, using repeated nested
cross-validation, permutation testing, and out-of-bag bootstrap uncertainty estimation.

This is a generic implementation. Study-specific adaptations (e.g. a tracer-specific
TSPO PET version) may exist in a given study's own `code` subdataset, built on top of
this generic template.

It is designed for **small to moderate sample size neuroimaging datasets** where feature
dimensionality can approach or exceed sample size.

Elastic Net combines:

- **L1 (lasso) regularization** → feature selection
- **L2 (ridge) regularization** → shrinkage and stability

This combination allows models to:

- handle **high-dimensional data (p ≥ n)**
- perform **automatic feature selection**
- reduce **overfitting**
- provide **interpretable feature weights**

Typical neuroimaging inputs include:

- PET ROI binding values
- fMRI ROI beta estimates
- cortical thickness / morphometry
- functional connectivity edges
- graph metrics
- multimodal ROI feature matrices

---

## Pipeline Architecture

The pipeline estimates predictive performance using **repeated nested cross-validation**.

### Outer Cross-Validation

Purpose: estimate **generalization performance**.

Workflow:

1. Split data into **K folds**
2. Train model on **K−1 folds**
3. Test on the **held-out fold**

Metrics:

- AUC (primary metric)
- accuracy
- sensitivity
- specificity

---

### Inner Cross-Validation

Purpose: tune the Elastic Net hyperparameters:

- **alpha** — L1 vs L2 regularization balance
- **lambda** — regularization strength

For each outer training fold (`selectENetHyperparams`):

1. Evaluate the **alpha × lambda grid** in every inner fold, each fold preprocessing
   itself
2. Average the inner-CV AUC **across inner folds** for each (alpha, lambda)
3. Select by `opts.tuneRule`: `'1se'` (default) takes the most regularized pair whose
   fold-averaged AUC is within one standard error of the best; `'max'` the plain argmax
4. Refit once on the whole outer training fold at the selected pair

The lambda path is the same `opts.lambdaGrid` in the nested CV, the bootstrap and the
permutation null (`enetLambdaGrid`).

---

### Repeated Cross-Validation

The outer CV procedure is repeated **nRepeats** times.

Benefits:

- reduces variance of performance estimates
- enables feature stability analysis
- improves reliability of interpretation

---

## Input Data Structure

### Feature Matrix

```
X : [n × p]
```

| Dimension | Meaning |
|-----------|--------|
| n | number of subjects |
| p | number of features |

Example features:

- PET ROI binding
- fMRI ROI beta estimates
- cortical thickness
- connectivity strengths
- graph metrics

---

### Outcome Vector

```
Y : [n × 1]
```

Accepted formats:

- numeric
- logical
- categorical
- string
- cell array of strings

Internally converted to:

```
yNum = double(Y == max(Y))
```

The **maximum label becomes the positive class**.

---

## Preprocessing

### Scaling

Scaling is performed **inside each cross-validation fold** to prevent data leakage.

Example (z-score):

```
Xtrain_z = (Xtrain − mean(Xtrain)) / std(Xtrain)
Xtest_z  = (Xtest − mean(Xtrain)) / std(Xtrain)
```

Supported scaling modes:

```
opts.scale = 'zscore'   (default)
opts.scale = 'center'
opts.scale = 'none'
```

For most neuroimaging datasets **z-score scaling is recommended**.

---

### Covariate control (fold-wise nuisance regression)

Covariates are regressed out **inside every cross-validation fold**, with the
nuisance coefficients estimated on the training fold only and then applied to
both folds:

```
opts.covariates     = [n x nCov] numeric, one ROW per subject   (default [])
opts.covariateNames = {'age','sex'}                              (default auto)
```

Do **not** add a column of ones; the intercept is handled internally. Encode
categorical covariates as dummy columns beforehand. Leaving `opts.covariates`
empty reproduces the previous behaviour exactly.

The order of operations is **residualize, then scale**, applied at every
preprocessing site: outer folds, inner tuning folds, bootstrap resamples and
learning-curve subsamples. Two consequences worth knowing:

- The scale constants are computed on the *residualized* data, so the model's
  inputs really do have unit variance in the space it operates in. This matters
  for Elastic Net, which penalises the supplied columns directly.
- Residualization lowers `rank(Xtrain)` by up to `rank(C)`, so any rank-based
  cap is applied after it.

### Do not pre-residualize

Residualizing the feature matrix before running the pipeline fits the nuisance
model on all subjects, so each test fold influences the coefficients later used
to transform it. Pass the covariates in `opts.covariates` instead.

The bias is not the intuitive one: when a covariate drives all the apparent
association, full-sample residualization lands far *below* chance, while the
fold-wise route returns chance. The case for the fold-wise version is that it is
**unbiased and leakage-free** in both regimes, not that it removes optimism
([measured](VALIDATION.md#do-not-pre-residualize)).

### Note for classification

Y stays binary, so only X is residualized (`opts.residualizeY` is not offered).
If a covariate is itself associated with the class, removing it from X also
removes part of the class signal, so the controlled estimate is **conservative
by design**.

---

## Hyperparameters

Default settings are designed for **small neuroimaging datasets**.

| Parameter | Default |
|----------|---------|
| outerK | 5 |
| innerK | 4 |
| nRepeats | 50 |
| nPerm | 1000 |
| nBoot | 500 |
| learningSteps | 6 |

Elastic Net parameters:

| Parameter | Default | Notes |
|---|---|---|
| alphaGrid | `[0.05 0.1 0.25 0.5 0.75 0.9 1]` | lasso–ridge mixing: 1 = lasso (sparse), near 0 = ridge-like (dense) |
| lambdaGrid | `logspace(-3,1,25)` | regularization strength; larger = more shrinkage, more zeros |
| tuneRule | `'1se'` | inner-CV selection rule, `'1se'` \| `'max'` (see [Inner Cross-Validation](#inner-cross-validation); [measured](VALIDATION.md#elastic-net-hyperparameter-selection)) |
| selectionTopK | `min(20, max(3, ceil(0.25*p)))` (p = number of features), capped at p−1 | the top-K window used to compute `results.selectionFrequency` |
| doFinalModel | `false` | add the interpretation-only [final model](#final-model-interpretation-only) |

Generic additions:

| Parameter | Default | Notes |
|---|---|---|
| scale | `'zscore'` | scaling mode inside every fold: `'zscore'` \| `'center'` \| `'none'` |
| globalFun | `'mean'` | global baseline feature: `'mean'` \| `'median'` \| `'weighted'` \| function handle; any other name is an error |
| globalWeights | `[]` | [p x 1] non-negative weights for `globalFun = 'weighted'` (e.g. voxel counts) |

### Reproducibility

```
opts.seed = 1    (default)
```

Results are reproducible from run to run **and independent of parallel pool
size**: every `parfor` iteration, including the nested-CV stage, draws from its
own substream ([history](VALIDATION.md#reproducibility)).

---

## Output Structure

The pipeline returns a MATLAB structure:

```
results
```

### Cross-validated performance

- `results.AUC`
- `results.AUC_PR` (precision-recall AUC; useful when positives are rare)
- `results.ACC`
- `results.SENS`
- `results.SPEC`
- `results.ACC_balanced` (mean of sensitivity and specificity; useful under imbalance)

Fold-level metrics:

- `results.allAUC`
- `results.allAUC_PR`
- `results.allACC`
- `results.allSENS`
- `results.allSPEC`
- `results.allACC_balanced`

Primary estimate:

```
results.AUC
```

---

### Model Selection

- `results.selectedAlpha`
- `results.selectedLambda`
- `results.tuneRule`
- `results.betaStore`
- `results.interceptStore`
- `results.featureWeights`
- `results.meanFeatureWeight`

Elastic Net produces **sparse models**, meaning many coefficients may be exactly zero.

---

### Final Model (Interpretation Only)

Off by default. With `opts.doFinalModel = true` the pipeline additionally fits one
Elastic Net on all subjects at the median selected alpha (snapped back onto
`opts.alphaGrid`) and the median selected lambda:

- `results.betaFinal`
- `results.interceptFinal`
- `results.finalAlpha`
- `results.finalLambda`

If that fit fails the pipeline warns and leaves these fields unset. As for the PLS
pipelines, the final model is for **interpretation only**, not for performance
evaluation. It is off by default because, for a sparse model, the mean of the CV betas
(`results.meanFeatureWeight`) is a defensible bagged weight map, whereas a single
full-data fit commits to one arbitrary support set; the plotter works from the
CV-averaged weights either way.

---

### Feature Importance / Stability

- `results.featureStability`
- `results.signStability`
- `results.selectionFrequency`
- `results.selectionTopK`

`selectionTopK` records the actual top-K window used (either `opts.selectionTopK` or the
auto-computed default) when calculating `selectionFrequency`.

Interpretation guideline:

| Stability | Interpretation |
|---|---|
| > 0.8 | highly stable |
| 0.4–0.8 | moderate |
| < 0.4 | unstable |

---

### Other `results` fields

| field | meaning |
|---|---|
| `covariateInfo` | struct: `.used`, `.names`, `.nCov`, `.rank`, `.residualizeY`, `.order`, `.permScheme`. Records whether fold-wise covariate regression was applied and how. |
| `quickCV_observed`, `quickCV_observed_PR` | observed statistic computed with the same quick-CV estimator that generates the permutation null. `permutation_p` is tested against this, not against the headline metric ([why](#the-p-value-uses-a-matched-estimator)). |
| `seed` | the RNG seed actually used; results are reproducible from it and independent of parallel pool size. |
| `*_global_cv` | cross-validated companion to the in-sample global-signal baseline. Compare the model against the `_cv` value, not the in-sample one ([below](#global-baseline-model)). |

---

## Global Baseline Model

A simple baseline logistic model is also computed using a **global feature**, by default:

```
mean(X,2)
```

Output:

```
results.AUC_global
results.AUC_PR_global
```

This helps determine whether **regional information improves prediction** beyond
global signal.

The two fields above are computed **in-sample**: the logistic model is fit on all
subjects and predicts those same subjects, so they are not comparable to the
cross-validated `results.AUC`. Cross-validated counterparts are now reported alongside
them, run through the same repeated outer CV:

```
results.AUC_global_cv
results.AUC_PR_global_cv
```

The in-sample fields are unchanged and retained for continuity. **Compare the
`_cv` fields against the model**, not the in-sample ones.

### Choosing the global feature

`opts.globalFun`, computed by `computeGlobalFeature`:

| value | global feature |
|---|---|
| `'mean'` (default) | unweighted mean across the p features: every feature counts equally, whatever its size |
| `'median'` | median across the features |
| `'weighted'` | `X*w/sum(w)` with `w = opts.globalWeights` ([p x 1], non-negative), e.g. the voxel count of each parcel/ROI for a volume-weighted whole-brain value |
| function handle | `@(X) -> [n x 1]`, for anything else |

Any other value is an error ([history](VALIDATION.md#global-baseline-model)).

### Testing the global signal, and whether the pattern adds to it

Two questions, in this order: is there a global effect at all, and does the
multivariate pattern add to it?

1. **Global permutation p.** `results.permutation_p_global` compares
   `AUC_global_cv` with `globalBaselineCV` rerun on `opts.nPerm` permutations
   (`results.allpermAUC_global`), and likewise `results.permutation_p_PR_global` for the PR-AUC. The
   global model has no inner tuning loop, so, unlike the model's own
   permutation test, the observed value and the null come from the same
   estimator and no quickCV surrogate is involved. Covariates are handled as in the model: they are regressed out of the global feature inside every training fold, and labels are permuted freely (the Kennedy scheme).
2. **Global bootstrap CI.** `results.AUC_global_CI`, from
   `results.allbootAUC_global`: the global model scored out-of-bag on the
   **same** `opts.nBoot` resamples as the model.
3. **Model minus global.** Because both are scored on the same resamples,
   `results.allbootDeltaAUC` is a paired distribution. `results.deltaAUC_CI` is its
   percentile CI, `results.deltaAUC_propLE0` the proportion of resamples in which
   the model does not beat the global baseline, and `results.deltaAUC` =
   `AUC - AUC_global_cv` the point estimate.

The global permutations use their own random-number substreams and the
bootstrap reuses the model's own draws, so these fields leave every other result
unchanged ([verified](VALIDATION.md#global-baseline-model)).

---

## Permutation Testing

Permutation testing evaluates whether performance exceeds chance.

Procedure:

1. Shuffle outcome labels
2. Re-run the quick cross-validated Elastic Net routine
3. Compute AUC (and precision-recall AUC)

Outputs:

```
results.allpermAUC
results.permAUC
results.quickCV_observed
results.permutation_p
results.allpermAUC_PR
results.permAUC_PR
results.quickCV_observed_PR
results.permutation_p_PR
```

A healthy null distribution should be **centered near 0.5**.

---

### The p-value uses a matched estimator

`results.permutation_p` is computed against `results.quickCV_observed`, **not**
against the headline `results.AUC`.

The null distribution is produced by the quick CV routine (which tunes alpha and
lambda internally), while the headline number comes from repeated nested CV.
Testing one estimator's observed value against the other's null is badly
miscalibrated, so both sides of the p-value use the quick routine
([measured](VALIDATION.md#the-p-value-uses-a-matched-estimator)). Likewise
`results.permutation_p_PR` is computed against `results.quickCV_observed_PR`.

`results.AUC` remains the number to report as performance. The p-value uses
the `(sum(perm >= obs) + 1) / (nValid + 1)` convention, so it can never be
exactly zero.

**p-values from runs predating this change are inflated**, and Elastic Net results
from before the fold-averaged tuning rule were selected with far too little
regularization ([details](VALIDATION.md#elastic-net-hyperparameter-selection)).

---

## Bootstrap Confidence Intervals

Uncertainty in AUC is estimated using **out-of-bag (OOB) bootstrap sampling**.

Procedure:

1. Sample subjects **with replacement**
2. Train model on the **in-bag sample**
3. Tune alpha and lambda within the in-bag sample
4. Evaluate AUC on the **out-of-bag subjects**
5. Repeat `nBoot` times

Outputs:

```
results.allbootAUC
results.bootAUC
results.AUC_CI
```

Because evaluation occurs on **OOB subjects rather than the bootstrap sample**,
bootstrap estimates are typically **more conservative** than naive bootstrap approaches.

Nested cross-validation remains the **primary performance estimate**.

---

## Learning Curves

Learning curves estimate how performance changes with **sample size**.

Outputs:

```
results.learningSizes
results.learningAUC
```

Interpretation:

- increasing curve → more data likely improves performance
- plateau → model approaching its achievable limit

---

## Summary

`ENet_neuroimaging_pipeline` provides:

- robust performance estimation
- automatic feature selection
- interpretable neuroimaging features
- permutation-based statistical inference
- bootstrap uncertainty estimation
- feature stability diagnostics

These properties make it well suited for **small-sample neuroimaging
machine-learning studies**.
