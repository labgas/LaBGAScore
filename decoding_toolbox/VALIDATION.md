# decoding_toolbox — measurements, audit and defect history

The evidence behind [`README.md`](README.md): the runtime measurements behind its rules,
and the 2026-09-30 audit of `template_xclass_acc`. Numbers are dated measurements on one
run each; re-derive them before relying on them. How to run the scripts is in the README.

The benchmark of `LaBGAScore_decoding_SVM_between_subjects` against its successor in the
LaBGAS fork of CANlab_help_examples is in that fork's
[`VALIDATION.md#between-person-svm`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/VALIDATION.md#between-person-svm).

## `LaBGAScore_decoding_SVM_between_subjects.m`

**`scaling_regime`.** `'strict'` (train-only `'across'` scaling, linear kernel re-derived
on every fold of every permutation) was measured **12–25× slower** than `'kernel'` on a
whole-brain run.

## Running and publishing

**`perm_chunks`.** 105 chunks on a 21-worker pool means 5 waves and 5× the feature
extraction, measured at **5.4 days**, where 21 chunks on 21 workers took well under one.

## Status and known issues

### `SVM_between_subjects` — tested

Overhauled and run in anger, including the header, before it was made legacy on
2026-12-22.

### `template_xclass_acc` — audited and repaired 2026-09-30, not yet re-run

Tested once, some time ago, and not since. An audit on 2026-09-30 found a blocking syntax
error and a set of correctness problems; all are now fixed, and `checkcode` went from 8
messages to **0**. The script has **not been run against data since the repairs** — that
needs a study with a fitted first-level model.

**What was wrong, and what changed**

| was | now |
|---|---|
| `signrank(inputs{var},(100/size(conds2include,2));` — a missing closing parenthesis, reported by `checkcode` as `NOPAR`. **The file did not parse, so the script could not run in any form.** | fixed, and the chance level is derived rather than hardcoded (below) |
| `labelnames{label}` indexed by condition NUMBER, so `conds2include = [2 4]` populated `{2}` and `{4}` and left `{1}` and `{3}` empty — empty labels then flowed into `decoding_describe_data` and every figure | indexed by POSITION in `conds2include`, and preallocated per subject |
| the subject count was the leaked loop counter `firstsub`; right by accident, undefined if the subject list was empty | an explicit `nsubs`, with the listing filtered to directories and an error when it is empty |
| the mask was resampled to subject 1 and reused, with nothing checking the others shared that space | still resampled once, but every later subject's `dim`/`mat` is checked against the reference and a mismatch is an error |
| `signrank(…, 100/nConditions)` silently assumed TDT returns percentages; a proportion-scaled matrix would have been tested against a chance level 100× too high, returning a "significant" result for every condition | the scale is detected from the data, the chance level follows, and which one was used is printed |
| `cfg.scale.estimation = 'all'` hardcoded, with a comment claiming it is "equivalent to no scaling" | a `scaling_regime` option (`'kernel'`/`'strict'`), the same choice and the same reasoning as `SVM_between_subjects` |
| `cfg.plot_selected_voxels = 500` | `0`, as in the between-subjects script |
| `set(gcf,'WindowState','maximized')` on five figures, `drawnow, snapnow` on only one | `plugin_set_figure_size` and `drawnow, snapnow` throughout, plus a chance line on the boxplot |
| `'Colors','rgbm'` — four hardcoded colours for a variable number of conditions | `lines(n_conds)` |
| `ranovatbl`, `margmeanstbl`, `posthoctbl`, `p` and `stats` computed but never saved | saved alongside the rest |
| the `htmlsavedir` guard warned *"DSGN variable not found"*; the set-up-paths script went by three different names | both corrected |
| `['group_level_stats' cfg.analysis …]` → `group_level_statswholebrain_…` | separator added |
| three blocks of commented-out plotting code; five variables growing in loops | removed; all preallocated |

The header was rewritten to the numbered-step style used in `firstlevel/` and in
`SVM_between_subjects`: what each step does, which TDT function it calls, the full option
list including the three variables taken from the workspace rather than set in the script,
and an explicit ASSUMPTIONS block.
