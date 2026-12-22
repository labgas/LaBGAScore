# plot_ENet_diagnostics_neuroimaging — User Guide

`plot_ENet_diagnostics_neuroimaging` is a visualization and diagnostics helper for
**Elastic Net** results produced by the companion pipeline (`ENet_neuroimaging_pipeline`).

It mirrors the structure of the PLS-DA plotting utilities and provides standardized
figures, tables, and brain maps for interpreting Elastic Net models trained on ROI-level
neuroimaging data (PET, fMRI, structural MRI, connectivity, etc.).

It creates:

- ROI importance tables
- importance vs robustness scatter plots
- NIfTI maps for model weights and stability
- multi-slice brain figures
- top-K feature plots
- feature stability plots
- hyperparameter selection histograms
- optional post-selection logistic regression statistics

The function assumes the atlas labels **1..p correspond to the feature order in X**.

---

## Quick start

```matlab
% After running the ENet pipeline:
% results = ENet_neuroimaging_pipeline(X,Y,opts);

ROI_table = plot_ENet_diagnostics_neuroimaging(...
    results, X, Y, roiNames, atlasFile, ...
    'OutPrefix','ENet_run1');
```

---

## Inputs

### `results` (struct)

Elastic Net results structure produced by the pipeline.

Required fields:

```
results.meanFeatureWeight   [p×1]
results.featureWeights      [p×runs]
```

Optional fields:

```
results.selectionFrequency
results.featureStability
results.selectedAlpha
results.selectedLambda
```

| field | meaning |
|---|---|
| `meanFeatureWeight` | mean beta across CV runs |
| `featureWeights` | beta estimates across runs |
| `selectionFrequency` | proportion of runs where feature appears in Top-K |
| `featureStability` | proportion of runs where beta ≠ 0 |
| `selectedAlpha` | alpha selected in nested CV |
| `selectedLambda` | lambda selected in nested CV |

### `X`

Feature matrix `[n × p]` used in the ENet pipeline.

Used for:

- dimension checks
- optional post-selection logistic regression

### `Y`

Binary outcome vector `[n × 1]`.

Accepted formats:

- numeric
- logical
- categorical
- string
- cellstr

Internally converted to:

```
yNum = double(Y == max(Y))
```

### `roiNames` (cellstr/string, length p)

Vector of ROI labels.

If empty the function generates:

```
ROI_001
ROI_002
...
ROI_p
```

### `atlasFile` (char/string)

Path to labeled atlas NIfTI.

Requirements:

```
atlas labels 1..p = ROIs
0 = background
```

Each voxel with label i receives the value of feature i.

---

## Name–Value Options

| Option | Default | Meaning |
|---|---|---|
| `TopN` | 20 | rows printed from ROI table |
| `FreqThresh` | 0.5 | robustness threshold for selection frequency |
| `WeightThresh` | 0 | robustness threshold for \|meanWeight\| |
| `MapPrctile` | 70 | percentile threshold for weight map |
| `DoPostSelection` | true | perform logistic refit |
| `OutPrefix` | `'ENet'` | prefix for exported files |
| `RelaxIfEmpty` | true | relax thresholds if none pass |
| `UnderlayFile` | `''` | optional structural underlay NIfTI for the multi-slice figure (must match `atlasFile`'s voxel space/dimensions) |

**Note:** the number of top features shown in plots/tables ("TopK" in the figures/output
sections below) is **not** a name-value option you can pass to this function. It is
taken from `results.selectionTopK` (set by the ENet pipeline) if present, otherwise
auto-computed as `min(20, max(3, ceil(0.25*p)))`.

---

## Outputs

### `ROI_table` (MATLAB table)

Returned table with columns:

```
ROI
meanWeight
absMeanWeight
selectionFrequency
featureStability
RobustContributor
```

Also written to:

```
<OutPrefix>_ROI_weights_stability.csv
```

---

## Files created (exports)

### CSV

```
<OutPrefix>_ROI_weights_stability.csv
<OutPrefix>_postselection_refit_table.csv
```

### NIfTI maps (requires SPM)

```
<OutPrefix>_meanWeight_map.nii
<OutPrefix>_selectionFreq_map.nii
<OutPrefix>_featureStability_map.nii
<OutPrefix>_meanWeight_map_thresh.nii
```

---

## Figures created (interactive MATLAB figures)

### 1. Importance vs robustness

Scatter plot of

```
|meanWeight| vs selectionFrequency
```

Features passing robustness thresholds are labeled.

### 2. Brain slice visualization

Three rows:

1. meanWeight map
2. selectionFrequency map
3. featureStability map

Slices are selected automatically from atlas regions.

### 3. Top-K feature weights

Bar plot of the strongest mean ENet weights.

### 4. Feature stability plot

Stem plot of `featureStability`, representing the proportion of CV runs where the
coefficient was non-zero.

### 5. Hyperparameter histograms

If available,

```
results.selectedAlpha
results.selectedLambda
```

histograms summarize the hyperparameters selected during nested CV.

---

## Robust contributor definition

Default rule:

```
|meanWeight| > WeightThresh
AND
selectionFrequency ≥ FreqThresh
```

Default values:

```
WeightThresh = 0
FreqThresh = 0.5
```

### When `RelaxIfEmpty = true`

If no feature passes thresholds, thresholds are relaxed to the **75th percentile** for
visualization.

---

## Optional post-selection inference

If enabled:

1. Top-K non-zero features are selected
2. Logistic regression is fit:

```
fitglm(Xsel, yNum, 'Distribution','binomial', ...
       'Link','logit','LikelihoodPenalty','jeffreys-prior')
```

Output table includes:

```
Beta_refit
SE
OddsRatio
pValue
```

These statistics are **post-selection summaries**, not formal inference.

---

## Atlas / feature alignment checklist

Ensure:

1. columns of X correspond to features 1..p
2. `results.meanFeatureWeight` uses the same order
3. atlas labels correspond to those indices

Common issues:

- atlas labels not contiguous
- atlas contains fewer labels than features
- ROI order mismatch

The function errors on a label missing from `1..p` rather than mapping wrongly (see
[Input contracts](#input-contracts)).

---

## Interpreting Elastic Net importance metrics

### meanFeatureWeight

Average coefficient across CV runs.

- sign → direction of association
- magnitude → relative importance

### selectionFrequency

Proportion of runs where feature appears among top weights.

Typical interpretation:

| frequency | meaning |
|---|---|
| > 0.7 | highly robust |
| 0.4–0.7 | moderate |
| < 0.4 | unstable |

### featureStability

Proportion of runs where coefficient ≠ 0.

Reflects **sparsity stability** of the model.

---

## Dependencies

Required:

- MATLAB Statistics and Machine Learning Toolbox
- SPM (`spm_vol`, `spm_read_vols`, `spm_write_vol`)

---

## Minimal reproducible call

```matlab
ROI_table = plot_ENet_diagnostics_neuroimaging(...
    results, X, Y, roiNames, atlasFile, ...
    'OutPrefix','Study1_ENet', ...
    'FreqThresh',0.5);
```

---

## Input contracts

Three requirements are checked up front. All three abort **before** any NIfTI or
figure is written ([what they replaced](VALIDATION.md#plotter-input-contracts)).

### Atlas labels must be exactly `1..p`

The painting loop is `for i = 1:p, mask = atlasData == i`, so atlas integer
label `i` must BE feature `i`. `validateAtlasLabels` errors when a label in
`1:p` is missing from the atlas volume, and warns when the atlas carries labels
beyond `p` (those regions simply stay empty in the maps). A gap would otherwise
shift every later feature onto the wrong region, with nothing in the map to show
it. Gaps arise whenever an ROI loses all of its voxels during masking or
resampling.

If you hit this error, rebuild the ROI atlas so its labels run `1..p` without
gaps, or subset `X` to match.

### `roiNames` must have exactly `p` entries

Names from a different ROI set, or the wrong number of them, would mislabel the
rows of `ROI_table`.

### `TopN` is capped at `p`

`TopN` is a display count, not a model setting.

---

## Pipeline `results` fields not used here

The pipeline also returns `covariateInfo`, `quickCV_observed`, `seed` and the
`*_global_cv` fields; this plotter does not need them and is unaffected if they
are absent. They are described under "Other `results` fields" in the
[pipeline README](README_ENet_neuroimaging_pipeline.md#other-results-fields). No field
the plotter reads was renamed or changed in meaning by the pipeline overhaul, so
previously saved `results` structs still plot correctly.

With `opts.doFinalModel = true` the pipeline also returns `results.betaFinal`,
`results.interceptFinal`, `results.finalAlpha` and `results.finalLambda`
([final model](README_ENet_neuroimaging_pipeline.md#final-model-interpretation-only)).
The plotter does not use them: it works from the CV-averaged weights, so its normal
input is the same whether or not the option is set.
