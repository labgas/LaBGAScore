# PLSDA_neuroimaging_pipeline — User Guide

## Overview

`PLSDA_neuroimaging_pipeline` implements a robust **Partial Least Squares Discriminant Analysis (PLS-DA)** pipeline for neuroimaging feature matrices.

PLS-DA is particularly well suited to neuroimaging settings where:

- features are strongly correlated  
- the number of features may approach or exceed the sample size  
- prediction and interpretation both matter  

The pipeline is designed for **subjects × features** datasets such as:

- PET ROI binding values  
- fMRI ROI beta estimates  
- cortical thickness or morphometry  
- connectivity or graph-derived features  
- multimodal ROI feature matrices  

The architecture emphasizes:

- repeated nested cross-validation  
- leakage-free preprocessing  
- inner tuning of latent variables (LVs)  
- permutation testing  
- **out-of-bag (OOB) bootstrap confidence intervals**  
- feature importance and stability metrics  
- learning curves  

---

## Pipeline Architecture

The pipeline uses **repeated nested cross-validation**.

### Outer Cross-Validation

Purpose: estimate **generalization performance**.

Workflow:

1. Split data into **K folds**
2. Train on **K−1 folds**
3. Test on the **held-out fold**

Metrics:

- AUC  
- accuracy  
- sensitivity  
- specificity  

---

### Inner Cross-Validation

Purpose: select the optimal number of **latent variables (LVs)**.

For each outer training fold:

1. Evaluate LV = 1 … maxLV  
2. Select the LV with the highest inner-CV AUC  

---

### Repeated Cross-Validation

The outer CV procedure is repeated **nRepeats** times.

Benefits:

- reduces variance of performance estimates  
- improves robustness of LV selection  
- enables feature stability summaries  

---

## Input Data Structure

### Feature Matrix

```
X : [n × p]
```

| Dimension | Meaning |
|-----------|--------|
| n | subjects |
| p | features |

Example features:

- PET ROI binding  
- fMRI ROI beta estimates  
- cortical thickness  
- graph metrics  
- connectivity strengths  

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

Scaling is performed **inside each cross-validation fold** to prevent leakage.

Example:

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

For most neuroimaging feature matrices **z-score scaling is recommended**.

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

The order of operations is **residualize, then scale**, and it is applied at
every preprocessing site: outer folds, inner tuning folds, bootstrap resamples
and learning-curve subsamples. Two consequences worth knowing:

- The scale constants are computed on the *residualized* data, so the model's
  inputs really do have unit variance in the space it operates in.
- Residualization lowers `rank(Xtrain)` by up to `rank(C)`, so the latent-
  variable cap is applied after it.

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

Y stays binary, so only X is residualized (`opts.residualizeY` is not offered —
a residualized Y would break `perfcurve`, `lassoglm` and the `scores > 0.5`
rule).

If a covariate is itself associated with the class, removing it from X also
removes part of the class signal, so the controlled estimate is **conservative
by design**. That is a property of confound control, not a defect.

---

## Hyperparameters

Default settings are designed for **small neuroimaging samples**.

| Parameter | Default |
|----------|---------|
| outerK | 5 |
| innerK | 4 |
| nRepeats | 50 |
| maxLV | 4 |
| nPerm | 1000 |
| nBoot | 500 |
| learningSteps | 6 |

The actual LV cap is constrained by **sample size and matrix rank** within each training fold.

### Reproducibility

```
opts.seed = 1    (default)
```

Results are reproducible from run to run **and independent of parallel pool
size**: every `parfor` iteration draws from its own substream
([history](VALIDATION.md#reproducibility)).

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

- `results.selectedLV`
- `results.betaStore`
- `results.featureWeights`
- `results.meanFeatureWeight`

---

### Final Model (Interpretation Only)

- `results.finalLV`
- `results.betaFinal`
- `results.varExplainedX`
- `results.varExplainedY`
- `results.finalXLoadings`
- `results.finalYLoadings`

---

### Feature Importance / Stability

- `results.VIP`
- `results.meanBeta`
- `results.sdBeta`
- `results.stabilityZ`
- `results.signStability`

These metrics help identify **robust contributors across resampling**.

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

A simple logistic model using:

```
mean(X,2)
```

Output:

```
results.AUC_global
results.AUC_PR_global
```

This tests whether regional patterns outperform a global signal shift.

The baseline above is computed **in-sample**: the model is fit on all subjects
and predicts those same subjects, so it is not comparable to the
cross-validated model performance sitting next to it. A cross-validated
counterpart is now reported alongside it, run through the same repeated outer
CV:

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

Permutation testing evaluates whether predictive performance exceeds chance.

Procedure:

1. Shuffle labels  
2. Re-run the quick cross-validated PLS-DA routine  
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

The null distribution is produced by the quick CV routine (which tunes the
number of LVs internally), while the headline number comes from repeated nested
CV. Testing one estimator's observed value against the other's null is badly
miscalibrated, so both sides of the p-value use the quick routine
([measured](VALIDATION.md#the-p-value-uses-a-matched-estimator)). Likewise
`results.permutation_p_PR` is computed against `results.quickCV_observed_PR`.

`results.AUC` remains the number to report as performance. The p-value uses
the `(sum(perm >= obs) + 1) / (nValid + 1)` convention, so it can never be
exactly zero.

**p-values from runs predating this change are inflated.**

---

## Bootstrap Confidence Intervals

Uncertainty in AUC is estimated using **out-of-bag (OOB) bootstrap sampling**.

Procedure:

1. Sample subjects **with replacement**  
2. Train model on the **in-bag sample**  
3. Tune latent variables within the in-bag sample  
4. Evaluate AUC on the **out-of-bag subjects**  
5. Repeat `nBoot` times  

Outputs:

```
results.allbootAUC
results.bootAUC
results.AUC_CI
```

Because evaluation occurs on **OOB subjects rather than the bootstrap sample**, bootstrap estimates are typically **more conservative** than naive bootstrap approaches.

Nested cross-validation remains the **primary performance estimate**.

---

## Learning Curves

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

`PLSDA_neuroimaging_pipeline` provides:

- robust performance estimation  
- latent-variable modeling suited for correlated neuroimaging features  
- permutation-based statistical inference  
- OOB bootstrap uncertainty estimation  
- feature importance and stability diagnostics  

This makes it well suited for **small-sample neuroimaging machine-learning studies** where **p ≈ n or p > n** are common.