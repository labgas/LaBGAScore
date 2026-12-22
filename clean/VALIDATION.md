# clean — validation and defect record

The evidence behind `clean/`'s tools and rules: defects found in the checkers and
the dependency tooling, the corrections they led to, and the measured incidents behind
each git-annex rule. One top-level section per README, with headings that follow it.
Every number here is a **dated measurement** on a named dataset or clone set;
re-derive it before relying on it. How to use the tools is in
[`README.md`](README.md), [`README_provenance.md`](README_provenance.md) and
[`README_annex_github.md`](README_annex_github.md).

## Contents

- [README.md: the folder index](#readmemd-the-folder-index)
  - [Checkers](#checkers)
  - [One-off corrections](#one-off-corrections)
  - [Status](#status)
- [README_provenance.md: provenance and dependency tooling](#readme_provenancemd-provenance-and-dependency-tooling)
  - [Figure size and screen size](#figure-size-and-screen-size)
  - [Dependency documentation](#dependency-documentation)
  - [Keeping the record free of repositories nothing uses](#keeping-the-record-free-of-repositories-nothing-uses)
- [README_annex_github.md: GitHub and git-annex](#readme_annex_githubmd-github-and-git-annex)
  - [Reclaiming space with `git annex drop` — nine ways it goes wrong](#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)

## README.md: the folder index

### Checkers

#### dep_map variable detection before v1.1

`control_dep_map_inline_assign.m` assigns `vol` only after `;` or `,` on a line.
Before dep_map v1.1 (2026-12-10) such a variable was reported as a call into spm12
(MarsBaR's `@maroi_image/vol`); that false edge reached `LaBGAScore_cluster_key` in
`DEPENDENCIES.md`.

#### Why use_before_def.py needs two controls

Until 2026-10-05 it built its set of option-ish names from bare `name = value`
assignments only. The templates overwhelmingly use the one-line guard instead —

```matlab
if ~exist('x','var'), x = []; end
```

— whose assignment is not at the start of a line, so those options were never
recognised as options, recorded **zero uses**, and passed unconditionally. In
`prep_3a` that was **all 11 of 11** guarded options: the check could only ever
return PASS, and did. It was hiding a live case — `cv_seed_mvpa_reg_cov`, read
by the `tuned_seed` default four lines above its own guard, which would have
died on *"Unrecognized function or variable"* in any model script that did not
set `cv_seed_mvpa_reg_cov` itself (`a2_set_default_options` always does, which is
what masked it). The fix adds guard-form names to that set;
`control_use_before_def_guard.m` is the regression test, and the original
control covers the three-line spelling, whose assignment the old pattern did
see. Re-run across every template and study model directory after the fix: no
other live case.

**The lesson generalises past this checker.** A checker that silently examines
nothing reports PASS, which is indistinguishable from a clean result and worse
than no checker at all. A positive control per *idiom the checker must handle*,
not per *failure it was written for*, is what catches that.

### One-off corrections

**How often the stored `q_Storey` was raw p-values.** Where the old pi0 collapsed
towards 0, the `q >= p` floor handed the raw p-values back under an FDR name: in
47 of 73 families across the eight final models.

**The 2026-10-01 correction.** The eight final models were corrected in place on
2026-10-01, and each carries `results/README_storey_correction_2026-10-01.md`
recording that the tables now **supersede the `q_Storey` columns in the published
`results/html/` reports**, which were not regenerated. Everything else in those
reports — p-values, `q_BH`, effect sizes, all voxelwise results — is unaffected.

### Status

This folder is recent work and has been exercised in anger: the retrospective has
been run over two studies at both levels, `prov_protect_reflogs` over all 29
clones on the server, and the checkers against their own positive controls. Code
and headers were reviewed as they were written, so no audit findings are recorded
here — unlike `prep/` and `decoding_toolbox/`, which needed one.

## README_provenance.md: provenance and dependency tooling

### Figure size and screen size

**`plugin_set_figure_size` before it fitted the display.** Its fixed 16x10 inch
default needed 2128x1330 px, did not fit the LaBGAS server's 1718x1360 screen, and
was captured at 1718x1254 — **aspect 1.37 instead of 1.60**, i.e. exactly the
`WindowState maximized` behaviour it exists to avoid, and silently, since
`get(fh,'Position')` still reported 16x10. Now, on this server, 16x10 in becomes
12.7x7.91 in, captured at 1684x1052, aspect 1.601.

### Dependency documentation

Two traps seen on 2026-12-03 (v3.1.0) that removed correct edges without any error:

- **A second clone of a dependency.** With `osprey_2_9_0` cloned beside the lab's
  `osprey`, neither clone on the headless path, both `mrs` run scripts lost all 8
  of their Osprey edges.
- **Path order decides a method tie.** With canlab_single_trials first on the path,
  the JuSpace edge (via `get_wh_image`) disappeared. Moving canlab_single_trials to
  the end of the path restored the v3.0.0 result.

### Keeping the record free of repositories nothing uses

Together the six rules cut the `proj_cfs` second-level record from 1639 rows to 552,
eliminating BrainSpace, gift, cocoanCORE, MediationToolbox, MKDA, ooFmriDataObjML,
ExploreASL, JuSpace, osprey and `labgas.github.io` entirely. What survives —
CanlabCore, CanlabPrivate, CANlab_help_examples, canlab_single_trials, LaBGAScore,
Neuroimaging_Pattern_Masks, RobustToolbox, CoSMoMVPA — has been traced to real calls.

The false positives behind the rules:

- **Property declarations:** CanlabCore's `@atlas` property `labels` resolved to
  BrainSpace's `labels.m`.
- **Dot-calls:** properties are the common case here (`atlas_obj.labels`, `V.dim`,
  `V.fname`).
- **Core-language builtins:** CanlabCore defines `@region/table`; without the rule
  every `table()` call would count as a CanlabCore dependency. `find` and `split`
  are other builtins in that tree.
- **Repo-unique evidence:** `spm_defaults` exists in spm12, cocoanCORE *and*
  CanlabPrivate; treating it as evidence put all three in play, which is how
  cocoanCORE entered records for scripts that never touch it.


## README_annex_github.md: GitHub and git-annex

### Reclaiming space with `git annex drop` — nine ways it goes wrong

Measured examples for #1–#5 (`proj_bitter-reward`, 2026-10-02) are in the
[README_annex_github.md](README_annex_github.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong).
#6–#9 were found on 2026-10-08 while reclaiming ~1.1 TB across `proj_cfs` and
`proj_discoverie`.

**6. A `datalad push` after a selective drop.** Measured on `proj_cfs/secondlevel`:
6.24 GB dropped from five tracked models, then a `datalad push --to gin` intended
only to sync the location log began restoring it and was cut off by a 2-minute
timeout, leaving models 6/10/11 fully back and model_7 half back — a
partial-transfer fingerprint, not a bookkeeping glitch.

**7. Default vs tips-only `unused`.** On `proj_discoverie/derivatives` the default
reported **18801 keys / 83.90 GB**; the tips-only form
(`--used-refspec='+refs/heads/master'`) reported **22504 keys / 500.71 GB**. The
416.80 GB difference was almost entirely 431 unzipped `s6-*task-MIST*.nii` images
superseded in place by their `.nii.gz` twins.

**8. Remote-only keys.** `git annex unused --from gin` found **138.18 GB** in
`proj_discoverie/firstlevel` (the whole `model_1_basic` first-level output, long
since removed from the tree) and **55.23 GB** in `derivatives`, neither of which
appeared in any local list.

**9. https fetch URL, ssh push URL.** In 14 of 18 subdatasets across `proj_cfs` and
`proj_discoverie`. This stalled a `git annex drop` in `proj_discoverie/firstlevel`
for 68 minutes at zero I/O, on paths that did not even exist.

**`git annex whereused`** managed 88 of 19238 keys in several minutes and had to be
abandoned for the key-derivation lookup in "Telling a re-gzip from a real result".

#### One more on #3, because it recurred

Skipped on `proj_discoverie/secondlevel`, a 13.75 GB drop of models 20–30 removed
**9 keys shared with the kept models**: the per-ROI mask files (`Amyg_L.nii`,
`aINS_R.nii`, `Tha_L.nii` …) share one key across model directories. 49 files in
`model_2h`–`model_2l` became unavailable on GIN; found by re-running
`--not --in=gin` on the kept models afterwards, repaired by copying the 9 keys back.
