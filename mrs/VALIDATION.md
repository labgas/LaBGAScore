# mrs — validation and test record

The evidence behind `mrs/`'s templates: the 2026-11-30 audit, what its fixes did to
past results, and the test runs that checked them, under the same headings as
[`README.md`](README.md). Every number here is a **dated measurement** on a named
dataset (`proj_cfs`, `proj_moodbugs_wp2`); re-derive it before relying on it. How to
run the scripts is in [`README.md`](README.md).

## Contents

- [Using a repeated acquisition](#using-a-repeated-acquisition)
- [Known limitations and traps](#known-limitations-and-traps)
  - [Fixed on 2026-11-30](#fixed-on-2026-11-30)
  - [How the fixes were tested](#how-the-fixes-were-tested)
  - [Static analysis](#static-analysis)

## Using a repeated acquisition

The procedure in [README.md](README.md#using-a-repeated-acquisition) was tested end
to end on 2026-11-30 on a scratch copy of `proj_moodbugs_wp2` (2 subjects × 2
sessions; `BIDS` and `derivatives` as DataLad datasets with the study's
`.gitattributes`), switching sub-RIF009 ses-01 LINS from series 4 to 6.

- Step 4: only the switched session changed; the other three matched the old
  results within 2·10⁻⁵.
- Step 6: the re-gzipped `FilesSPM` maps and `BIDS` T1w were verified to hold the
  same images (all 16 maps and 4 T1w).

## Known limitations and traps

Established by reading the code and, where stated, by running it.

### Fixed on 2026-11-30

An audit found nine defects. They are listed because study copies made before
that date still carry them.

| # | script(s) | defect |
|---|---|---|
| 1 | run scripts | **Subject labels could land on another subject's results.** The run script built the stat file's subject list itself, with its own inclusion rule (an `mrs` folder whose first file looks like the right vendor, a non-empty `anat` folder), the same list for every voxel; the jobfile decided independently, per voxel, from the actual files. The run script then joined Osprey's tables side by side by position. When the two rules disagreed — a voxel missing for one subject, a differently named T1w — the join errored or, with equal row counts, silently shifted labels. Now the stat file is written from the files Osprey loaded, and the join checks row counts and subjects. **Checked on every existing result: `proj_cfs` pACC GE (n = 32), GE_Prob (32) and Philips (109), `proj_moodbugs_wp2` LINS and RINS (126 each, subjects and sessions) were all aligned.** |
| 2 | run scripts + jobfiles | `results_suffix` had to be set identically in two files, with nothing checking it, and was detected with `try`/`catch` around a commented-out line, so a value left over in the workspace was silently reused. Set in the jobfile only, the run script exported an older unsuffixed analysis. Now it is always defined (`''` by default), tested with `isempty`, and the run script checks the jobfile's output folder and stat file |
| 3 | all three kinds | voxel loops used `size(voxelnames,1)`, so a row cell `{'A','B'}` silently processed only the first voxel. Now `voxelnames(:)` and `numel` |
| 4 | `mrs2bids` | voxels were assigned in **alphabetical** file order, which equals acquisition order only while series numbers have one digit: series `10_2` sorts before `4_2`, swapping voxel names. Now numeric series order |
| 5 | `mrs2bids` | it called `LaBGAScore_prep_s0_define_directories` directly (not the study's copy), and `s0` errors unless `derivatives/fmriprep` already lists every subject — so it could only run after fMRIPrep, and its "create missing BIDS subject folder" branch could never run |
| 6 | `mrs2bids` | the Philips file-count check allowed 4 files per voxel where there are 2 and caught only too many; too few gave an index error, and a third series (a repeated voxel) was silently ignored. The GE multisession check used `size(plist,2)`, always 1, so it never fired. Now an exact count per vendor, a skip with a description, and `series2use` |
| 7 | Philips jobfiles | a missing `_ref` file stopped the whole job at `dir_ref(end)`, after the metabolite file had already been added to the list |
| 8 | multisession jobfiles | the test for an unzipped T1w built `anat/<sub>/<ses>_T1w.nii` (a `filesep` where `_` belongs), so that branch never ran and `.nii.gz` was always used. Harmless in effect |
| 9 | `mrs2bids` + jobfiles | `mrs2bids` kept the source extension's case, while the jobfiles look for `.SDAT` exactly; a lower-case export would have been silently skipped. Now `mrs2bids` writes upper case |

In passing: the run scripts now reject an unknown `quant_method` up front, the
"secondlevel missing" error names the right folder, and the session label is
`sprintf('ses-%02d')`, identical to the old `'ses-0%d'` below ten sessions.

**What the fixes did to past results.** The audit checked whether these defects
had affected `proj_cfs` and `proj_moodbugs_wp2`:

- #1: no — all five result sets aligned row for row (above).
- #4: no — all series numbers were single digits.
- #2, #3, #5, #7, #8, #9: no effect on any existing result.
- #6: in four sessions one voxel was acquired twice and the old script used the
  first acquisition; the sessions are listed in
  [README.md](README.md#fixed-on-2026-11-30), because which acquisition to use is
  a decision for each study.

No study needs a rerun because of these fixes: study copies in `code/mrs` were
not changed, and the test below reproduces their numbers.

### How the fixes were tested

On 2026-11-30, on scratch copies of real data (study copies regenerated from the
fixed templates, `sourcedata`/`BIDS`/`derivatives` reduced to a few subjects):

- **`mrs2bids`**: `proj_cfs` (2 GE + 2 Philips subjects) reproduced 10/10 BIDS
  files byte for byte; `proj_moodbugs_wp2` (2 subjects × 2 sessions) reproduced
  32/32 with `series2use` set for sub-RIF009 ses-01, and skipped that session
  with its series and offsets listed without it. A synthetic session with series
  4 and 10 and lower-case extensions got the right voxel order and upper-case
  names.
- **Negative controls** (each behaved as intended): a row-vector `voxelnames`; a
  GE session with one P-file for two voxels; an incomplete Philips acquisition;
  mixed vendors; a wrong `series2use` against existing BIDS files (8 "differs,
  NOT overwritten" warnings, counted in the summary); a dangling annex symlink as
  the target; `results_suffix` set in the jobfile only; a jobfile `rootdir`
  pointing at another project; a missing `_ref` (that subject skipped, the three
  file lists still equal in length).
- **Full Osprey runs** (load to overview, headless) against the existing results:

  | run | datasets | compared with | result |
  |---|---|---|---|
  | `proj_cfs` GE | 2 | `derivatives/osprey/pACC/GE` tsvs | identical, all per-subject tables, tissue fractions and QM |
  | `proj_cfs` Philips | 2 | `OspreyTestResults_pACC_Philips.xlsx` | identical, all 39 columns |
  | `proj_moodbugs_wp2` LINS, RINS | 4 each | `OspreyTestResults_<voxel>_Philips.xlsx` | metabolites identical; `QC.relResA` within 0.011 % |

  Two expected differences: `*GroupNormed*` tables normalise to the group's mean
  tissue fractions, so they change with the subjects included; `QC.relResA` (fit
  residual relative to noise) varies at the fifth significant digit between runs.
  Subject and session labels were right in every test spreadsheet.

**Test inputs must be copies.** These runs first linked the T1w files to the
studies' annex objects. Osprey gzips the T1w back in place, wrote through the
link, and changed six annex objects in `proj_cfs` and `proj_moodbugs_wp2`. Only the
compression bytes changed, not the images; the objects were restored from GIN on
2026-12-01. Build a test project with `cp -L`, never with links into a study.

### Static analysis

`clean/LaBGAScore_check_all_scripts.m` (MATLAB's `checkcode`) reports no syntax
errors in `mrs/` before or after these fixes, only preallocation hints in the
jobfiles' file-list loops. It caught none of the nine defects: they are
cross-script disagreements and wrong assumptions about the data, found by reading
the scripts side by side and checking them against `proj_cfs` and
`proj_moodbugs_wp2`.

**The two run scripts are identical except for their defaults**, and the four
jobfiles share most of their code. A fix has to go into each copy.
