# Validation and benchmarks: stats_tools

The evidence behind the defaults in `stats_tools/`: estimator comparisons, defects
found, calibrations, cross-checks against SAS, R and Python, and audit findings. One
top-level section per README, under that README's headings:
[`README.md`](README.md) (MATLAB functions and the PROC MULTTEST example) and
[`sas_macros/README.md`](sas_macros/README.md) (effect-size macros). Usage is in those
READMEs. Every number here is a **dated measurement** on the named dataset or
simulation; re-derive it before relying on it for a different design.

## Contents

- [MATLAB functions and the FDR example](#matlab-functions-and-the-fdr-example)
  - [`LaBGAScore_Storey_FDR`](#labgascore_storey_fdr)
  - [The five SAS example datasets](#the-five-sas-example-datasets)
- [SAS macros](#sas-macros)
  - [Why these exist: the published defect](#why-these-exist-the-published-defect)
  - [`mixed_effectsize.sas`](#mixed_effectsizesas)
  - [`es_identify.sas`: the ME/CFS audit](#es_identifysas-the-mecfs-audit)

---

## MATLAB functions and the FDR example

Supports [`README.md`](README.md). Only `LaBGAScore_Storey_FDR` and the PROC MULTTEST
example carry measurements; none are recorded for the ComBat or dummy-coding functions.

### `LaBGAScore_Storey_FDR`

#### The `mafdr` defect

The function was rewritten because the previous version called `mafdr`, accepted its
π₀ unless it exceeded 0.99, and floored q at p. On real `proj_cfs` data that produced

- 8 ROI SVM p-values → π₀ = 0.895, fine;
- 8 ROI GLM p-values → π₀ = 0.012, i.e. a claim that ~99% of 8 tests are
  non-null, from p-values between .04 and .52.

In the second case every q fell below its own p, so the `q >= p` floor (correct in
itself) handed back the **raw p-values under the name q**. An uncorrected p reported
as an FDR q is the worst failure available here, and it is **data-dependent**: the
same code gave a sane answer on the other set, so one run cannot reveal it. The old
0.99 guard only ever caught the *conservative* direction (π₀ → 1, where Storey
harmlessly degenerates to BH); the damaging direction is π₀ → 0.

#### The spline, validated against SAS (2026-10-01)

The spline used to delegate to `mafdr`, which is a *different* estimator, and that was
why the function disagreed with PROC MULTTEST while labelling its output "SAS:
spline". On two 7-p-value sets:

| p-values | SAS (METHOD=SPLINE) | this function | `mafdr` (old) |
|---|---|---|---|
| `.0063 .0046 .1097 .0017 .0190 .0025 .8031` | 0.17670 | **0.17670** | 0.00319 |
| `.3913 .0124 .2928 .1349 .2515 .0839 .7543` | 0.02547 | **0.02547** | 0.00677 |

n×π₀ reproduces SAS's "estimated number of true nulls" too (1.23693, 0.17829). Three
details decide it, and all three were wrong before: the λ grid is `(0:19)/20` (SAS's
`NLAMBDA=20`), not the `'lambda'` option's default `0.2:0.1:0.5`; the smoother is a
natural cubic **smoothing** spline with 3 effective df; and the estimate is read at
the **last λ (0.95), not at λ=1**. Storey & Tibshirani's paper writes π₀ = s(1), while
the qvalue package and SAS both read off max(λ); at λ=1 those two sets give 0.14133
and **−0.02118** (reported as `info.spline_pi0_at_lambda1`).

Both validated examples have an empty upper tail (max p = 0.8031 on the first: the
condition that produced `mafdr`'s 0.003), so both trip the identifiability warning.
SAS's own answer on the second (π₀ = 0.025, i.e. 0.18 of 7 hypotheses null) is not
credible either: agreement with SAS is exact, which is not the same as either number
being usable.

#### Why `'decreaseslope'` and not `'sas'`: the null simulation

Measured with `LaBGAScore_Storey_FDR` on 400 simulated datasets per cell, m = 8, all
nulls, nominal FDR 0.05:

| π₀ (m₀) estimator | realised FDR | degenerate π₀ |
|---|---|---|
| `SPLINE` (`'sas'`; SAS's default for `PFDR`) | **0.178** | 25.5% of runs |
| `DECREASESLOPE` (`'decreaseslope'`) | 0.065 | 0.0% |

Where signal exists, `DECREASESLOPE` also beats plain BH on power (0.711 vs 0.674).
The spline does not control FDR at small m; `DECREASESLOPE` does. It became the
default on 2026-10-01, in the function and in `sas_code/proc_multtest_fdr.sas` alike.
The 0.0% is also why the λ-curve guard is off under `'decreaseslope'`: the estimator
never touches the λ curve, so it cannot fail that way.

#### Calibrating the `#{p>0.05}` benchmark

On the six cases where the right answer is known:

| case | n | #p>.05 | benchmark | π₀ before | π₀ after |
|---|---|---|---|---|---|
| SAS example 1 | 7 | 2 | 0.301 | 0.003 | 0.177 |
| SAS example 2 | 7 | 6 | 0.902 | 0.007 | 0.025 |
| proj_cfs m2b | 8 | 7 | 0.921 | 0.012 | 0.000 |
| proj_cfs m2c | 8 | 8 | 1.053 | 0.246 | 0.863 |
| moodbugs roi{2} | 8 | 6 | 0.789 | 0.034 | 0.570 |
| moodbugs roi{4} | 8 | 5 | 0.658 | 0.128 | 0.815 |

All six "before" values sit below a third of their benchmark, so **this check would
have caught the `mafdr` defect on its first run**. After the fix it still fires on SAS
example 2 and proj_cfs m2b, correctly: both have an empty upper tail and π₀ is not
identifiable in either.

#### The new default makes the benchmark check quieter

Measured over the five SAS example sets, the 73 p-value families of the eight final
second-level models, and 1500 random panels (m uniform on 5–20, a random number of
true effects ~ Beta(0.2, 8)):

| | π₀ **below** benchmark | trips the benchmark check (π₀ < benchmark/3) |
|---|---|---|
| five SAS examples | **3 of 5** | 0 of 5 |
| 73 real families | **23 (32%)** | 0 (0%) |
| 1500 random panels | **41.7%** | 0.6% |
| …the same panels under `'sas'` | 85.3% | 51.6% |

So the benchmark check went from firing on half of all panels to almost never: it is
calibrated at a *third* of the benchmark, which is where the spline used to live and
`'decreaseslope'` does not. Meanwhile π₀ still sits below the benchmark in roughly a
third to a half of cases. Those are mildly anti-conservative estimates: not absurd,
not flagged, and still worth a look.

The right-hand column counts the benchmark check alone. The `unreliablePi0` warning
fires whenever `info.reliable` is false, which under `'sas'` also counts the λ-curve
checks: over a separate run of 2000 random panels (function header, "judge pi0"),
`info.reliable` was false in **78.5%** of panels under `'sas'` and **0.3%** under
`'decreaseslope'`.

On the five SAS examples the residual shortfalls are CytokinesT1 at 2.00 against 2.1
(negligible), VTROI at 11.00 against 12.6 (mild), and **CytokinesT2 at 3.00 against
6.3: half the benchmark, and the one case of the five where the choice of estimator
deserves a second look.**

### The five SAS example datasets

The five p-value sets in `sas_code/proc_multtest_fdr.sas`, computed with
`LaBGAScore_Storey_FDR`, which reproduces PROC MULTTEST exactly: the spline on the
first two to five decimals, and `DECREASESLOPE` on both of those against real SAS
output (m₀ = 2 and m₀ = 3, q-values agreeing to 5e-5). m₀ per estimator:

| dataset | m | #p>.05 | benchmark m₀ | **`DECREASESLOPE`** | `SPLINE` (`'sas'`) | `LOWESTSLOPE` (`'lsl'`) |
|---|---|---|---|---|---|---|
| CytokinesT1 | 7 | 2 | 2.1 | **2.00** | 1.24 | 6.00 |
| CytokinesT2 | 7 | 6 | 6.3 | **3.00** | *0.18* | 5.00 |
| VTROI | 14 | 12 | 12.6 | **11.00** | 7.50 | 13.00 |
| K1ROI | 14 | 1 | 1.1 | **14.00** | *0.00* | 14.00 |
| SCFAs | 4 | 4 | 4.2 | **4.00** | *1.06* | 4.00 |

Read the `DECREASESLOPE` column against the benchmark: it is at or near it on four of
five, where the spline sits far below on three (italicised). That is the whole case
for the changed default, on five real datasets. `LOWESTSLOPE` (= SAS's `ADAPTIVEFDR`
default) is the more conservative of the two slope estimators on every dataset here,
and lands *above* the benchmark where `DECREASESLOPE` lands below it; they disagree
materially on CytokinesT1 (2 against 6).

**CytokinesT1**: both pass, but they still disagree. `DECREASESLOPE`'s m₀ = 2 lands
exactly on the benchmark, and the smallest p-value, 0.0017, still comes back as
q = 0.0025: even a passing m₀ moves things. *(Confirmed against SAS.)*

**CytokinesT2** is the clearest spline failure: six of seven p-values exceed 0.05, yet
`SPLINE` puts the number of true nulls at 0.18. `DECREASESLOPE` says 3, better but
still half the benchmark, so **this dataset does not fully pass even under the new
default**. Treat its q-values as optimistic and revisit the choice of estimator.
*(Confirmed against SAS: q = 0.3913, 0.0372, 0.2928, 0.1349, 0.2515, 0.1259, 0.7543.)*

**SCFAs** shows the floor of the method: m = 4, all above 0.17, and `SPLINE` claims
1.06 nulls. `DECREASESLOPE` returns 4, i.e. it declines to find signal and reproduces
plain FDR exactly. Four tests cannot support estimating m₀, and the right estimator
says so rather than guessing.

**K1ROI** is the instructive edge case. Thirteen of fourteen p-values are *below*
0.05, so the benchmark is low (1.1) and a small m₀ is genuinely plausible, but
`SPLINE` returns exactly 0, which cannot be right. `DECREASESLOPE` returns 14, so here
the lab default is the *conservative* one and its q-values equal BH's. This is the one
dataset of the five where the new default costs power rather than saving it, and the
shape of data (nearly everything significant) where that trade is cheap.

---

## SAS macros

Supports [`sas_macros/README.md`](sas_macros/README.md).

### Why these exist: the published defect

In the ME/CFS analysis the reported quantity was the old script's `partial_eta_2`
itself, not one of the other two statistics it computes under a different name: the
name was right and the arithmetic was wrong.

#### When it bites, and when it does not

Substituting the definitions into `ss_error = mse * (_freq_ - numdf)`, the `mse`
cancels out entirely and the old partial eta-squared reduces to

```
numdf*F / (numdf*F + N_obs - numdf)
```

against the correct `numdf*F / (numdf*F + DenDF)`. **The two agree if and only if
`N_obs - numdf = DenDF`**, and that needs two independent things to hold: the
residuals dataset must contain only the rows the model fitted, and `DenDF` must be the
observation-scale residual df.

The second is decided by the **df method in force**, not by whether the effect crosses
subjects:

| Df method | Where `DenDF` lands | The old formula |
|---|---|---|
| **Containment**, falling through (a `RANDOM` statement is present and no random effect contains the fixed effect) | observation scale, `N − rank(XZ)`, for *every* effect | **agrees**, between- and within-subject alike |
| **Between-Within** with a residual variance term (`CS`, `VC`, `AR(1)`) | stratifies: within ≈ observation scale, between = participant scale | agrees for within-subject effects, **fails** for between-subject ones |
| **Between-Within** under `type=UN` | participant scale for *every* effect: a saturated R-side leaves no within-subject stratum | **fails for all**, within-subject effects included |
| `kr` / `kr2` / `satterth` | fractional, in general neither scale | **fails** |

The published paper's worked example is the **second** case, which is why the
between/within distinction looks like the governing one. Case 1 (fev1: 72 patients ×
8 hours = 576 observations) reports partial eta-squared .029 / .082 / .057 for Drug /
Hour / Drug×Hour. Recomputed against the design's real denominator df:

| Effect | published | correct | error |
|---|---|---|---|
| Drug (**between**) | 0.029 | 0.199 | **6.9×** |
| Hour (within) | 0.082 | 0.095 | 1.2× |
| Drug×Hour (within) | 0.057 | 0.066 | 1.2× |

Do not generalise from it. A project whose models all carry a `RANDOM` statement lands
in the *first* row and agrees to within 1–2% even for between-subject factors, which
is why the bug survived so long.

#### `_freq_` is observations READ, not observations USED

Worse still, `_freq_` counts rows in the `OUTPM=` dataset, and `OUTPM=` keeps one row
per observation the procedure **read**, including rows dropped for a missing response
or covariate. In a long file laid out on the longest outcome's timepoint grid the gap
is large:

| | rows read | rows used | `DenDF` |
|---|---|---|---|
| every model on the ME/CFS long file | 1384 | 483 – 1312 | 124 – 161 |

So `_freq_` took the value 1384 in *every* model regardless of how many observations
that model actually fitted, while the denominator df it was standing in for ranged
from 124 to 161. Published partial eta-squared values came out between 3× and 9× too
small.

### `mixed_effectsize.sas`

#### Eta-squared reconstructed from F: measured error (caveat 2)

The error in `FROM_F` eta-squared is the **product** of the MSE inflation (a) and the
Wald-versus-OLS F difference (b), which can compound or partly cancel. Cross-checked
against R (`effectsize`, `lme4`/`lmerTest`) and Python (`pingouin`, `statsmodels`) on
a simulated 120-subject × 4-timepoint design:

| effect | `N_obs/DenDF` | MSE inflation | actual eta² error |
|---|---|---|---|
| group (between) | 4.10 | 4.03 | **1.29×** |
| time (within) | 1.36 | 1.34 | **4.47×** |
| group × time | 1.36 | 1.34 | **4.47×** |

So the error is **not** predictable from the degrees of freedom: the worst row has the
*smaller* ratio. An earlier version of the README said the inflation was roughly
`N_obs / DenDF`. That was wrong; this table is the evidence, and the macro now warns on
every row under `FROM_F`.

#### Denominator df under unstructured covariance

Verified against the exact multivariate (Hotelling/Wilks) test on a simulated
164-subject × 4-timepoint design with a deliberately non-spherical UN covariance:
exact df were **161** (between) and **159** (within), where SAS's Between-Within
printed 161 throughout. Two df out of 160; the effect on partial eta-squared was at
most 0.006.

#### Cross-validated against R and Python (2026-09-01)

Simulated repeated-measures design: 120 subjects × 4 timepoints, between-subject
`group`, within-subject `time`, subject-level covariate, random intercept; fitted with
`lme4`/`lmerTest` (Kenward-Roger) and with `pingouin.mixed_anova`.

**Partial eta-squared: exact agreement across three implementations.**

| Implementation | Result |
|---|---|
| this macro: `(NumDF × F)/(NumDF × F + DenDF)` | reference |
| R `effectsize::F_to_eta2()` | identical to 1e-16, 4/4 effects |
| Python `pingouin.mixed_anova(effsize='np2')` | identical to 1e-16, 3/3 effects |

pingouin arrives at it from a **real** repeated-measures sum-of-squares decomposition
rather than from F, and still lands on the same number. That confirms the formula is
an algebraic identity, not an approximation.

**Confidence interval: this macro is the more accurate of the two.** Both invert the
noncentral F. Checking where the returned bounds actually place the tail probability
(target 0.975 / 0.025):

| | lower | upper |
|---|---|---|
| this macro (`FNONCT`, exact inversion) | 0.975000 | 0.025000 |
| R `effectsize` (optim-based NCP search) | 0.972129 | 0.020694 |

Bounds differ by about 0.003–0.004 in eta-squared units. **Do not "correct" this macro
to reproduce R's numbers**: R's are the approximate ones here.

`eta2_method = DIRECT` was checked against `car::Anova(type=3)` in R and
`statsmodels.anova_lm(typ=3)` in Python, both with sum-to-zero contrasts (which Type
III requires: with default treatment contrasts, Type III SS for main effects in a
model containing an interaction are not what you want).

#### Correspondence with `PROC GLM`: numeric check

The algebraic identity is in the README. Verified numerically on an unbalanced 2×3
factorial with Type III sums of squares:

| Effect | NumDF | F | SAS definition | Formula used here | Difference |
|---|---|---|---|---|---|
| group | 1 | 0.9276 | 0.01935469684 | 0.01935469684 | 0 |
| time | 2 | 10.8113 | 0.31509459617 | 0.31509459617 | 5.6e-17 |
| group×time | 2 | 7.8300 | 0.24992026401 | 0.24992026401 | 2.8e-17 |

Semipartial (plain) eta-squared, `SS_effect/SS_total`, likewise agrees exactly,
confirming that reconstructing `SS_effect` as `NumDF·FValue·MSE` is exact in the
fixed-effects case.

### `es_identify.sas`: the ME/CFS audit

**Implied `_freq_`.** Twenty published values across seven ME/CFS models implied `f`
between 1313 and 1485, median **1381**, against a printed Number of Observations Read
of **1384** in every one. The spread is entirely two-significant-figure rounding.

**The ratio test misled.** In the same audit the `r/(q × F)` test passed at a spread
of 1.14 against a tolerance of 1.15, and the wrong conclusion (`eta_2` rather than the
buggy `partial_eta_2`) survived several rounds of review because of it.

**Wrong-variable `eta_2`.** Neither test can detect it; reading the source code is how
the RMSSD/HR variance swap was found.
