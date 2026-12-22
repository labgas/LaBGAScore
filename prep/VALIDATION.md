# prep — audit and defect history

The evidence behind [`README.md`](README.md): what the 2026-09-30 audit of these scripts
found and fixed, and how far that has been verified. Dates and counts here are dated
findings; re-check them before relying on them. How to run the scripts, and the traps that
still apply, are in the README's
[Known limitations and traps](README.md#known-limitations-and-traps).

## Known limitations and traps

### Fixed on 2026-09-30

An audit of these scripts found six real defects, all since repaired. They are listed
because study copies made before that date still carry them:

| script(s) | defect |
|---|---|
| both `s1` | `pheno_tsv = false` stopped on an undefined `pheno_file` — the accumulation and write after the subject loop were not guarded by `if pheno_tsv`, so the documented option did not work |
| both `s1` | the duplicate-logfile check tested `size(logfilepath,1) > 1` on the single path string `fullfile` returns, which can never exceed one row; two matching logfiles fell through to the `~isfile` branch and were reported as *"logfile missing"*, silently skipping the run. The check now runs on the `dir()` result |
| `s1` (single-session) | the "ambiguity about time zero" errors referenced an undefined `subjs{sub}`, so that branch died on the undefined variable instead of reporting the real problem |
| both `s1` | an **empty** `time_zero` was not caught, only a duplicated one; a logfile with no `Trial == 0` `Pulse` row silently yielded an empty table. Now an explicit error |
| both `s2` | `gzip('s6*')` hardcoded the default prefix while `prefix` is an option: changing `prefix` matched nothing, left the smoothed images unzipped, and the following `delete('*.nii')` removed them — **silently destroying the smoothing output**. Both zip and delete are now driven by the list `gunzip` returns |
| `s0` | `spmrootdir` was derived with `strsplit(...,'/spm.m')`, hardcoding a forward slash and so failing on Windows; now `fileparts` |

Three further improvements went in at the same time: the `sourcedata` and `BIDS` listings
are now filtered to directories like the `derivatives` one (a stray file named `sub-*` used
to be counted as a subject); an empty listing is now reported as *"no sub-\* directories
found"* rather than surfacing as a confusing list mismatch; and `s0`'s
`CLEAN UP OBSOLETE VARIABLES` section, previously an empty heading, now clears what it
promises.

The two `s2` scripts were also made consistent with each other: the smoothing body existed
in four verbatim copies (two per file, one per branch of the `subjs2smooth` test) and is
now a single loop in each, over a subject index resolved beforehand.

### Static analysis

`clean/LaBGAScore_check_all_scripts.m` (MATLAB's `checkcode`) catches none of the defects
above — they are undefined variables, unreachable branches and ordering problems, not
parse errors. It reports 0 parse-level messages across `prep/` both before and after these
fixes. `clean/use_before_def.py` and `clean/set_after_use.py` cover the two ordering
classes. The rest needs reading, which is how this list was produced.

### Verification status

These fixes are verified by reading and by `checkcode`, **not** by running the scripts:
that needs a study's logfiles and fMRIPrep output.
