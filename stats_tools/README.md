# stats_tools — statistics helpers used across the pipeline

Four MATLAB functions that are not specific to any one analysis, plus SAS code
in two flavours: macros for mixed-model effect sizes, and a worked example of
multiple-comparison correction with PROC MULTTEST.

```
functions/              4 MATLAB helpers (below)
sas_macros/             mixed_effectsize.sas, es_identify.sas  -> own README
sas_code/               proc_multtest_fdr.sas, a worked FDR example for the lab
VALIDATION.md           the evidence behind the defaults, for both READMEs
```

**[`sas_macros/README.md`](sas_macros/README.md) is authoritative for the
effect-size macros** — a different language, its own conventions, and its own
caveats. The benchmarks, SAS cross-checks and defect histories behind the
defaults described here are in [`VALIDATION.md`](VALIDATION.md).

---

## `functions/`

| function | |
|---|---|
| `LaBGAScore_Storey_FDR.m` | Storey positive-FDR q-values, with a π₀ estimate that is **checked rather than trusted** |
| `LaBGAScore_combat_fit.m` | fits ComBat harmonisation parameters on a **training set only** |
| `LaBGAScore_combat_apply.m` | applies those fitted parameters to held-out data |
| `LaBGAScore_dummy_code.m` | dummy-codes a k-level factor into k−1 indicator columns |

Each carries a full header; what follows is only what you would want to know
before choosing to call one.

### `LaBGAScore_Storey_FDR`

> **Recompute Storey q-values from before 2026-10-01.** Until then the default π₀
> came from `mafdr`'s spline, which collapses toward 0 at small m; before the
> 2026-09-17 rewrite that returned the raw p-values under the name q
> ([the `mafdr` defect](VALIDATION.md#the-mafdr-defect)).

Methods: **`'decreaseslope'` (default since 2026-10-01)**, `'sas'`, `'lambda'`,
`'spline'`, `'lsl'`, `'bky'`, `'bh'`.

**Why `'decreaseslope'` and not `'sas'`.** `'sas'` reproduces PROC MULTTEST's
PFDR exactly, failures included — and at the sample sizes this lab works at, the
failures dominate: the SAS spline does not control FDR at m = 8, `DECREASESLOPE`
does and still beats plain BH on power
([null simulation](VALIDATION.md#why-decreaseslope-and-not-sas-the-null-simulation)).
`'sas'` is unchanged and still available — use it when reproducing a SAS run is
the point. The lab's SAS example sets `M0=DECREASESLOPE` to match (see below).

**The spline is implemented here, and matches SAS exactly**
([validated 2026-10-01](VALIDATION.md#the-spline-validated-against-sas-2026-10-01));
it no longer delegates to `mafdr`. Like SAS and the qvalue package it reads π₀ at
the last λ (0.95), not at λ = 1 as Storey & Tibshirani's paper writes;
`info.spline_pi0_at_lambda1` reports the λ = 1 value so the choice stays visible.

**The `#{p>0.05}` sanity benchmark.** `info.pi0_benchmark` reports
`#{p>0.05}/(n·0.95)`, clamped at 1, and π₀ falling below a third of it earns an
entry in `info.reasons`. This is not a competing estimator — it's a cheap check
on whichever π₀ the chosen method returned.

It works because it *is* Storey's estimator at λ = 0.05, resting on the same
fact: under the null p ~ Uniform(0,1), so only (1−λ) of the true nulls land above
λ. That is what the `/(1−0.05)` divisor corrects for; using `#{p>0.05}/n`
instead undercounts the nulls — a 5% error at λ = 0.05, but a factor of two at
λ = 0.5.

It is a benchmark and **not** a replacement because small p is where the
*alternatives* live: every underpowered true effect is counted as a null, so the
estimate is biased **upward**. That makes it a one-sided reference —

| if π₀ is | then |
|---|---|
| **far below** the benchmark | suspect — and it is the direction that inflates significance |
| above the benchmark | usually benign, merely conservative |

— and a coarse one: at n = 8 it moves in steps of 1/(8·0.95) = 0.13, so it
catches order-of-magnitude disagreement, not fine differences. Note it estimates
a *mixture proportion* and never asserts any individual null is true, which is
why estimating π₀ at all is legitimate frequentist practice.

Calibrated on six cases where the right answer is known, **this check would have
caught the `mafdr` defect on its first run**
([calibration](VALIDATION.md#calibrating-the-p005-benchmark)).

**Where π₀ is identified, and when it isn't.** π₀ is read off the *top* of the λ
curve. With no p-value above the last λ, π̂₀(λ) is exactly 0 there and any
estimator extrapolating into that region collapses toward 0. That condition is
reported explicitly in `info.reasons` and raised as a warning. Exact agreement
with SAS is not the same as a usable number: both SAS validation sets trip it.
At small n with a thin upper tail, BH is the defensible choice.

> **The guard is on only for `'lambda'` and `'spline'`.** It is a veto on *one*
> failure mode — a λ-curve estimate extrapolating into an empty upper tail — so
> it applies only to the methods that read that curve.
>
> - **Off under `'sas'`** (the default until 2026-10-01, and still the method for
>   SAS cross-checks), deliberately: it reproduces SAS PROC MULTTEST's PFDR
>   exactly — the point, since LaBGAS cross-checks analyses against SAS — and
>   that fidelity includes not rejecting a π₀ the λ curve does not support. The
>   reliability flag in `info` is **advisory: reported, never enforced**.
> - **Off under the default `'decreaseslope'`** too, not because it is unpoliced
>   but because it never touches the λ curve and so cannot fail that way.
>
> Since 2026-10-01 an unreliable π₀ that is returned anyway raises
> `LaBGAScore_Storey_FDR:unreliablePi0`, so it cannot pass into a results table
> silently.

### `LaBGAScore_combat_fit` / `_apply`

ComBat split into fit and apply so that harmonisation can happen **inside a
cross-validation fold**: fit on the training fold, apply to held-out subjects.
`combat.m` as distributed fits on everything at once, which leaks held-out
information into the training features.

**Written and documented, but not yet called by anything** — see
[Notes](#notes) for what the decoding script does instead, and why that is
defensible there.

Two properties follow from that purpose and are worth knowing before use:

- **No covariates, deliberately** — `mod = []`, and a non-empty `mod` is
  rejected. This is structural, not a simplification: `combat.m` builds
  `stand_mean` from a design with the batch columns zeroed, so with covariates a
  subject's standardisation depends on that subject's own covariate values, and
  fitted parameters cannot be applied to a held-out subject. It also makes the
  harmonisation **label-blind**, the same invariant the decoding pipelines rely
  on — see [`decoding_toolbox/README.md`](../decoding_toolbox/README.md).
- **Every batch at apply time must have been present at fit time.** A site the
  training fold never saw has no estimated parameters, so **leave-one-site-out
  designs are not supported**. The R reference implementation raises the same
  error.

### `LaBGAScore_dummy_code`

A k-level factor needs k−1 columns. Coding three sites as a single −1/0/1 column
— as `proj_discoverie`'s `model_3a` does for `center` — treats them as *ordered*
and spends one degree of freedom, so it removes only part of the between-site
variance and imposes an ordering that does not exist. Any nuisance adjustment
for an unordered factor should go through this function.

Accepts numeric, logical, char, cellstr, string or categorical; returns double
indicator columns plus the level names and the input as a categorical.

### The new default does not retire the benchmark check — it makes it quieter

**Read this before concluding that the changed default means you can stop
looking.** `'decreaseslope'` fixes the *degenerate* failures — π₀ at or near 0,
asserting that essentially nothing is null — and fixes them thoroughly. It does
**not** guarantee π₀ is well estimated, and at these sample sizes it often is not.

The two come apart, which is the trap. Measured over the five SAS example sets,
73 real p-value families and 1500 random panels, the benchmark check went from
firing on about half of all panels under `'sas'` to almost never, while π₀ still
sits below the benchmark in roughly a third to a half of cases
([numbers](VALIDATION.md#the-new-default-makes-the-benchmark-check-quieter)).
Those are mildly anti-conservative estimates: not absurd, not flagged, and still
worth a look.

> **Silence from the function is no longer evidence that π₀ is sound.** Compare
> `pi0 * n` against `info.pi0_benchmark * n` yourself — both are returned for
> exactly this purpose — and treat a value materially below it as a reason to
> revisit the choice of π₀ estimator.

### And it is still worth comparing estimators

One estimator is one opinion, and a second costs one extra call. `'lsl'`
(LOWESTSLOPE, = SAS's `ADAPTIVEFDR` default) is the more conservative of the two
slope estimators on all five
[SAS example datasets](VALIDATION.md#the-five-sas-example-datasets), and lands
*above* the benchmark where `'decreaseslope'` lands below it. Where they disagree
materially, say which you used and why, or fall back to BH. Where they agree,
the q-values rest on much more than one number.

## `sas_code/proc_multtest_fdr.sas` — and the one check to do every time

A worked example running five real p-value sets through

```sas
proc multtest inpvalues=<data> fdr pfdr afdr m0=decreaseslope plots=all;
```

which puts three corrections side by side — **FDR** (Benjamini–Hochberg, assumes
π₀ = 1), **PFDR** (Storey, scales BH by an *estimated* number of true nulls m₀),
**AFDR** (adaptive, applies m₀ as a step-up procedure rather than Storey's scalar
rescaling) — plus the diagnostic plots, including the fitted m₀.

**`M0=DECREASESLOPE` is set deliberately and is the lab default.** Left to
itself, `PFDR` estimates m₀ with `SPLINE`, falling back to `BOOTSTRAP` — both of
which read m₀ off the *upper tail* of the p-value distribution, which at this
lab's sample sizes is nearly empty, so both extrapolate into a region with no
data and extrapolate *downward*. At m = 8 the spline default does not control
FDR; `DECREASESLOPE` does, and still beats plain BH on power where there is
signal ([null simulation](VALIDATION.md#why-decreaseslope-and-not-sas-the-null-simulation)).
The same change is now the default in `LaBGAScore_Storey_FDR`, so SAS and MATLAB
agree out of the box.

Two consequences of specifying `M0=`: it overrides **all** the per-adjustment
defaults, so `PFDR` and `AFDR` report the same m₀ (and usually the same
q-values); and the **LambdaPlot below is not produced**, since there is no λ
curve for `DECREASESLOPE`. To see *why* the spline fails on your data, run the
block once without `M0=` and read the plot — then report the `M0=DECREASESLOPE`
numbers. (That plot behaviour is from the SAS documentation, not measured here.)

**Everything turns on m₀, because q = (m₀/m) · q_BH.** Halve m₀ and every q
halves. So check it, using the benchmark described above:

> **How many p-values exceed 0.05?** That count, over 0.95, is itself a rough
> estimate of m₀, biased upward. An m₀ far *below* it is the direction that
> invents significance; at or above it is merely conservative.

Two estimates are wrong on their face regardless: **m₀ = 0** asserts no
hypothesis is null, and **m₀ < 1 with m < 10** claims less than one null among a
handful of tests.

### When the check fails

Syntax below is verified against the
[SAS/STAT 14.1 MULTTEST documentation](https://support.sas.com/documentation/onlinedoc/stat/141/multtest.pdf).

1. **Try another m₀ estimator** — the example already does, via
   `M0=DECREASESLOPE`. The option is `NTRUENULL=`, with **`M0=` as a documented
   alias**; `PTRUENULL=` takes a *proportion* instead of a count, and
   either accepts a plain number in place of a keyword. Keywords: `SPLINE`,
   `BOOTSTRAP`, `LOWESTSLOPE`, `DECREASESLOPE`, `LEASTSQUARES`, `KSTEST`,
   `MEANDIFF`. The defaults differ **by adjustment**, which is worth knowing
   before concluding two adjustments disagree about the data:

   | adjustment | default m₀ estimator |
   |---|---|
   | `PFDR` | `SPLINE`, falling back to `BOOTSTRAP` if the estimate is nonpositive or the spline's slope at the last λ exceeds 0.1 × the range of fitted values |
   | `ADAPTIVEFDR` (alias `AFDR`) | `LOWESTSLOPE` |
   | `ADAPTIVEHOLM`, `ADAPTIVEHOCHBERG` | `DECREASESLOPE` |

   `LOWESTSLOPE` and `DECREASESLOPE` are the ones to reach for at small m: they
   read m₀ off the slope of the ordered p-values and need no well-populated upper
   tail — exactly what `SPLINE` and `BOOTSTRAP` lack when only a handful of
   p-values exceed 0.05. `DECREASESLOPE` is the lab default for that reason;
   `LOWESTSLOPE` is the natural second thing to try, and is the more conservative
   of the two on all five example datasets.
2. **Or report `ADAPTIVEFDR`**, but only if *its* m₀ passes the same check. Note
   that once `M0=` is specified both adjustments use the estimator you named, so
   this is no longer a second opinion on m₀ — drop `M0=`, or name a different
   estimator, to get one.
3. **Or report plain `FDR`.** Always defensible, and the honest answer when m₀ is
   not estimable — which it is not when only a handful of p-values exceed 0.05.

### Reading the diagnostic plots

`PLOTS=ALL` includes the two that matter:

| plot | what it is |
|---|---|
| **LambdaPlot** | *"MSE or NTRUENULL by lambda"* — produced for `PFDR`'s own default, or `NTRUENULL=SPLINE`/`BOOTSTRAP`, so **not** under the lab default; run once without `M0=` to see it. **This is the λ curve the estimate is read off**, so look at its right-hand end, where m₀ is taken: flat and settled means identifiable; erratic, rising, or implying a proportion above 1 means it is not, and no choice of λ rescues it |
| **RawUniformPlot** | raw p-values by rank plus their histogram. Near-uniform under a mostly-null family. Almost nothing above 0.05 (see K1ROI) says a small m₀ is plausible; flat across [0,1] says m₀ should be near m |

Do **not** set m₀ by hand without external grounds for the number: m₀ = m is
exactly BH, and anything lower buys significance by assumption rather than from
the data.

### What the five examples show

On the five example datasets `DECREASESLOPE` lands at or near the benchmark where
the spline falls far below it; CytokinesT2 still falls short even under the new
default, and on K1ROI (nearly everything significant) the default is the
conservative one. Per-dataset m₀ and SAS confirmations:
[VALIDATION.md](VALIDATION.md#the-five-sas-example-datasets).

## Dependencies

No CanlabCore or SPM dependency. `LaBGAScore_Storey_FDR` uses MATLAB's
Statistics and Machine Learning Toolbox for the spline fit. The ComBat functions
mirror the arithmetic of `combat.m` (Johnson, Li & Rabinovic 2007; Fortin's
MATLAB port) but do not call it.

## Notes

- These are **library functions** — safe to fix in place, and a behaviour change
  reaches every caller in every repo. Current callers:

  | function | called from |
  |---|---|
  | `LaBGAScore_Storey_FDR` | `decoding_toolbox/LaBGAScore_decoding_SVM_between_subjects.m`; `prep_3a_run_second_level_regression_and_save.m` and `h_signature_responses_group_diff.m` in the fork |
  | `LaBGAScore_dummy_code` | the same decoding script, and `prep_3a` in the fork |
  | `LaBGAScore_combat_fit` / `_apply` | **no caller yet** — see below |

- **The ComBat fit/apply pair is implemented but not yet wired in.** The
  decoding script names both in its comments and then calls plain `combat(...)`
  directly, harmonising once over all subjects rather than per fold. That is a
  defensible choice there and its header argues it: harmonisation is label-blind
  (`mod = []`) and applied identically to the real and permuted runs, so it
  cannot leak *labels* even when fitted on everything. The fit/apply pair exists
  for the stricter regime — where you want no held-out subject to influence the
  training-fold features at all — and is ready for a caller that wants it.
- `LaBGAScore_dep_map.m` walks `.m` files only, so `sas_macros/` is covered by
  no dependency tooling (see the root `CLAUDE.md`).
- The SAS macros' own README records which options have been exercised in SAS:
  the default `FROM_F` path of `%mixed_effectsize` has, against real models; the
  options still unexercised are listed there.
