# clean — infrastructure: provenance, dependencies, checkers, housekeeping

The only folder here that is not part of an analysis. Nothing in it produces a
result; it records how results were produced, catches the mistakes that waste a
day, and does the chores.

Almost everything is a **function called from elsewhere** rather than a script
you run by hand — 16 of the 17 `.m` files are functions, the exception being
`LaBGAScore_smart_parallel_pool_setup.m`. The two `.py` checkers and the three
`.sh` wrappers are run directly.

**[`README_provenance.md`](README_provenance.md) is authoritative for the
`prov_*` and `dep_*` tooling** — usage, the output fields, the six rules that stop
the call graph inventing dependencies, and the design. This file is an index, and
does not repeat it. **[`README_annex_github.md`](README_annex_github.md)** covers the
GitHub PAT and reclaiming space with `git annex drop`. **[`VALIDATION.md`](VALIDATION.md)** holds the measurements
and defect histories behind both files.

---

## What is here

### Provenance — which version of everything produced a result

| file | |
|---|---|
| `LaBGAScore_prov_publish.m` | drop-in replacement for the bare `publish()` in every script header; adds a provenance table to the HTML report plus a `.tsv`/`.mat` sidecar |
| `LaBGAScore_prov_snapshot.m` | records which version of every dependency was in place at the time of a run |
| `LaBGAScore_prov_resolve_retrospective.m` | reconstructs the same information for analyses **already** run, from each artifact's embedded date and each clone's reflog. Writes sidecars; never modifies existing files |
| `LaBGAScore_prov_gitinfo.m` | reads commit, branch, remote and dirty state straight from the plain-text files under `.git` — nothing shells out |
| `LaBGAScore_prov_gitstatus.m` | reimplements git's own dirty check; verified to reproduce `git status --porcelain` exactly |
| `LaBGAScore_prov_protect_reflogs.m`, `labgascore_prov_protect_reflogs.sh` | disables `gc.reflogExpire`, which otherwise prunes the perishable evidence the retrospective depends on after 90 days, silently |

### Dependencies — the generated documentation

| file | |
|---|---|
| `LaBGAScore_dep_build_index.m` | indexes every callable file under a root |
| `LaBGAScore_dep_map.m` | maps which dependency files a script actually reaches |
| `LaBGAScore_dep_report.m` | **generates** `DEPENDENCIES.md`, `dependencies.tsv` and `dependencies.yml` — never hand-edit those |

### Checkers — run all three before launching a long chain

| file | catches | |
|---|---|---|
| `LaBGAScore_check_all_scripts.m` | parse errors, plus style/performance suggestions listed separately | wraps MATLAB's `checkcode` over a whole tree |
| `use_before_def.py` | an option **read above the line that defines it** | a gate — dies at runtime with *"Unrecognized function or variable"* |
| `set_after_use.py` | an option **set below the line that already consumed it** | **advisory, not a gate** — legitimate reuse (`savefilename`, `figtitle`) trips it; expect a handful per model and read them |

`checker_positive_controls/` holds `run_controls.sh` plus **three** checker
control files — two for `use_before_def.py`, one per guard spelling, and one for
`set_after_use.py`. The runner asserts that each checker flags its own
control(s) and ignores the other's. (`control_mvpa_reg_cov_permutation.m` also
lives there but is a different animal: a runnable statistical control for
`prep_3a`'s permutation block, not a checker control. Both checkers scan it and
neither should flag it. The same goes for the dependency-tooling control below, so the runner reports six scripts.) **`checkcode` reports zero messages on any
control file** — measured, not assumed, which is exactly why these exist
alongside it. If a change to a checker makes its control pass, the checker is
broken.

`run_dep_map_control.m` (MATLAB, not run by `run_controls.sh`) checks
`LaBGAScore_dep_map`'s variable detection against
`control_dep_map_inline_assign.m`, where `vol` is a local variable assigned only
after `;` or `,` on a line. Dependency files generated before dep_map v1.1
(2026-12-10) can show such a variable as a call
([what it caused](VALIDATION.md#dep_map-variable-detection-before-v11)).
Run it after any change to the assignment regexes, then regenerate and diff the
dependency files: an edge that disappears must turn out to be a variable.

**Why `use_before_def.py` needs two controls.** Options are guarded in two
spellings, the three-line `if ... end` block and the one-line

```matlab
if ~exist('x','var'), x = []; end
```

`control_use_before_def_guard.m` covers the one-line form and the original control
the three-line form. Until 2026-10-05 the checker missed the one-line form and could
only return PASS; all templates and study model directories were re-checked after
the fix ([history](VALIDATION.md#why-use_before_defpy-needs-two-controls)).

Between them these three cover parse errors and the two ordering failures. They
do **not** catch undefined variables used at runtime, calls to functions that do
not exist, or logic bugs — those still need reading.

### Running and publishing

| file | |
|---|---|
| `LaBGAScore_run_reports.m` | publishes a chain of scripts and **fails loudly when one errors**. `publish()` catches a script error into the HTML and returns normally, so a crashed run otherwise raises nothing and exits 0 — the single biggest source of silently wrong results in this pipeline |
| `labgascore_run_headless.sh` | wraps the headless invocation, including the traps: `matlab -batch` cannot `publish()`, stdin must be redirected from `/dev/null`, and the MATLAB code goes into a temporary `.m` file rather than a one-line `-r` string |
| `LaBGAScore_check_display.m` | reports whether the current X2go session is big enough for a full-size report figure, and what to change if not. Applies to the **interactive** route only |

### One-off corrections

| file | |
|---|---|
| `LaBGAScore_stats_rederive_storey_q.m` | re-derives Storey q-values in **already saved** second-level results and reports what changes, without re-running any analysis. Possible because `q = pi0 * q_BH` floored at `p` is a scalar transform of p-values that the results tables already store next to the q-values — everything expensive produced those p-values. Report-only by default; `'write', true` with `'output','sidecar'` (the default) saves corrected tables as `*_storeyfix.mat` and leaves the originals alone, `'output','inplace'` overwrites them, and `'csv',true` writes a flat `.csv` beside each |

**Reading its report: `n_sig_BH` first, not `n_sig_old`.** The stored `q_Storey`
column is not always a correction — where the old pi0 collapsed towards 0 the
`q >= p` floor handed the raw p-values back under an FDR name
([how often](VALIDATION.md#one-off-corrections)). Scoring a corrected q against
that baseline makes every genuine improvement look like a lost result. `q_BH` is
the reference that is always valid, and an upper bound: since pi0 ≤ 1 the new q
can never be *stricter* than BH, so `n_sig_new > n_sig_BH` is power gained and
`n_sig_old > n_sig_BH` is significance the old column claimed without support.

**`'output','inplace'` refuses to write through a git-annex symlink**, and says
so rather than failing quietly. git-annex deduplicates by content hash, so one
object can back the identical table in several models; saving over the link
would edit that shared object and corrupt every model pointing at it. Run
`git annex unlock <file>` first — which leaves the previous version in annex
history, so the overwrite stays reversible.

> **The eight final models were corrected in place on 2026-10-01**: their tables
> supersede the `q_Storey` columns in their published `results/html/` reports
> ([record](VALIDATION.md#one-off-corrections)).

### Housekeeping

| file | |
|---|---|
| `LaBGAScore_clean_gzip_all_nii.m` | gzips `.nii` recursively under a folder |
| `LaBGAScore_clean_sourcedata.m` | cleans the `sourcedata` subdataset, branching on whether DICOMs are gitignored or annexed |
| `LaBGAScore_move_repos_matlabpath.m` | moves one repo below another on the MATLAB path and calls `savepath` — for when path order decides which of two same-named functions wins |
| `LaBGAScore_set_parallel_profile.m` | sets the lab-standard parallel settings for your own MATLAB account (profile `NumWorkers` 24, `PreferredNumWorkers` 12). Run once per user, and again after a MATLAB upgrade, in the desktop or with `matlab -nodisplay -r`: settings changed under `-batch` are not saved |
| `LaBGAScore_smart_parallel_pool_setup.m` | sizes a `parpool` to the smaller of the profile's `NumWorkers` and 75% of the physical cores not in use outside this session (the larger of other sessions' pool workers, counted with `ps`, and the CPU busy over 1 s, sampled from `/proc`); reuses a pool of the right size. The one **script** here; called from the second-level scripts before bootstrapping or permutation |

### GitHub authentication and reclaiming space with git-annex

| file | |
|---|---|
| `labgascore_rotate_github_pat.sh` | updates every place the GitHub PAT is stored, from one file, **after validating it against the API** so a bad paste cannot replace working credentials with broken ones |

How the shared GitHub PAT is stored and rotated, and the nine ways `git annex drop`
goes wrong when reclaiming space, are server operations rather than this folder's
code: see [`README_annex_github.md`](README_annex_github.md).


## Conventions

Two small things specific to this folder:

- **These functions use the `*USAGE*` header style** of the repo's *scripts*,
  not the MATLAB H1-line convention that `*/functions/` files use. Harmless, but
  it means `help <name>` gives you a section heading rather than a one-line
  summary, and the repo root's description of the two conventions does not quite
  cover this folder.
- **`.dep_index_*.mat` is a machine-specific cache** and is gitignored
  (`.gitignore:11`), so the one you will find here belongs to whichever machine
  last built an index.

## Dependencies

No CanlabCore or SPM dependency — that is the point of keeping this folder
separate. The provenance functions read `.git` as plain text rather than shelling
out to `git`, so they work on a clone with no `git` binary on `PATH`.
`matlab.codetools.requiredFilesAndProducts` is **not** usable in this tree and
should not be re-attempted: it aborts entirely on a syntax error anywhere in the
transitive closure, and there are 33 such files across the cloned repos.
`LaBGAScore_dep_map.m` records those as `unparseable` and carries on.

## Status

Recent work, exercised on real studies rather than audited
([what was run](VALIDATION.md#status)). The gap worth knowing about:
`LaBGAScore_dep_map.m` walks `.m` files only, so `stats_tools/sas_macros/` is
covered by nothing.
