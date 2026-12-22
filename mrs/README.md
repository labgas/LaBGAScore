# mrs — single-voxel MR spectroscopy with Osprey

Everything between the scanner's raw spectroscopy export and a results
spreadsheet per voxel: copying the raw files into BIDS, running
[Osprey](https://github.com/schorschinho/osprey) per voxel, and joining Osprey's
quality metrics, metabolite estimates and tissue fractions into one table.

Three of the seven scripts are templates that every study copies and adapts (the
jobfiles and the run script for its scanner); `mrs2bids` usually needs its
options only. This README says which is which, how the scripts hand off, and
which traps still apply. The 2026-11-30 audit (nine defects, their effect on past
results, how the fixes were tested) is in [`VALIDATION.md`](VALIDATION.md).

---

## Contents

- [What this is](#what-this-is)
- [Where mrs sits in the workflow](#where-mrs-sits-in-the-workflow)
- [Generic vs study-specific](#generic-vs-study-specific)
- [The scripts](#the-scripts)
  - [`LaBGAScore_prep_mrs2bids.m`](#labgascore_prep_mrs2bidsm)
  - [`LaBGAScore_mrs_run_osprey_Philips.m` / `_GE.m`](#labgascore_mrs_run_osprey_philipsm--_gem)
  - [The four Osprey jobfiles](#the-four-osprey-jobfiles)
- [How the scripts hand off](#how-the-scripts-hand-off)
- [What lands on disk](#what-lands-on-disk)
- [Dependencies](#dependencies)
- [Privacy: SPAR files hold names and dates of birth](#privacy-spar-files-hold-names-and-dates-of-birth)
- [Using a repeated acquisition](#using-a-repeated-acquisition)
- [Known limitations and traps](#known-limitations-and-traps)
- [`VALIDATION.md`](VALIDATION.md): audit, test runs and static analysis behind this README

---

## What this is

Seven MATLAB **scripts**, no functions:

| script | role |
|---|---|
| `LaBGAScore_prep_mrs2bids.m` | copy raw MRS files from `sourcedata` to `BIDS` under BIDS-style names |
| `LaBGAScore_mrs_run_osprey_Philips.m` | run Osprey per voxel on Philips data, export results |
| `LaBGAScore_mrs_run_osprey_GE.m` | the same for GE data; differs only in its option defaults |
| `LaBGAScore_mrs_osprey_jobfile_Philips.m` | Osprey jobfile, Philips, multisession |
| `LaBGAScore_mrs_osprey_single_sess_jobfile_Philips.m` | Osprey jobfile, Philips, single session |
| `LaBGAScore_mrs_osprey_jobfile_GE.m` | Osprey jobfile, GE, multisession |
| `LaBGAScore_mrs_osprey_single_sess_jobfile_GE.m` | Osprey jobfile, GE, single session |

They support unedited single-voxel PRESS (`seqType = 'unedited'`) from Philips
(`.SDAT`/`.SPAR`) and GE (`.7` P-files). There is no Siemens template;
`proj_SY-NAPS_WP2` has its own Siemens jobfile.

Philips and GE need separate jobfiles because eddy-current correction must be set
differently (`opts.ECC.raw = 0` for Philips PRESS, which the scanner already
corrects; `1` for GE). A study scanned on both, such as `proj_cfs` (MR8 and
PET/MR), runs both run scripts, each on its own subset of subjects.

## Where mrs sits in the workflow

```
sourcedata/sub-*/[ses-*/]mrs/        raw Philips SDAT/SPAR or GE P-files
        │
        ▼
   prep_mrs2bids ──────────────▶ BIDS/sub-*/[ses-*/]mrs/
                                  BIDS/sub-*/[ses-*/]anat/*_T1w.nii.gz  (from the
                                  usual BIDS conversion)
        │
        ▼
   <prefix>_mrs_s1_run_osprey_<scanner>      one run script per scanner
        │  for each voxel:
        ├─▶ OspreyJob(<prefix>_mrs_s0_osprey_[single_sess_]jobfile_<voxel>_<scanner>[_<suffix>].m)
        ├─▶ write stat file from the files Osprey loaded
        ├─▶ OspreyLoad → Process → Fit → Coreg → Seg → Quantify → Overview
        │                              derivatives/osprey/<voxel>/<scanner>/...
        └─▶ join Osprey's tables ───▶ secondlevel/mrs/<voxel>/OspreyTestResults_*.xlsx
```

Statistics on the spreadsheet happen outside this folder.

**Run everything from the root of the superdataset.** `mrs2bids` and `s0` both
set `rootdir = pwd`; `mrs2bids` errors if it finds no `sourcedata` and `BIDS`
there.

## Generic vs study-specific

| script | status | what must change per study |
|---|---|---|
| `prep_mrs2bids` | **generic** | `voxelnames`, `nr_sess`; `series2use` when a voxel was acquired twice |
| `mrs_run_osprey_<scanner>` | **generic** | `study_prefix`, `voxelnames`, `nr_sess`, `quant_method` (to be agreed per study) |
| the four jobfiles | **template** | `rootdir`, `voxelname`; the Osprey settings in sections 1 and 2 when the sequence or analysis differs; T1w file name when a study uses another (`proj_cfs` GE uses `_T1w_mrs`) |

The shipped option values are real study values, not placeholders: the Philips run
script and multisession jobfiles carry `proj_moodbugs_wp2`'s (`moodbugs2`,
`LINS`/`RINS`, two sessions), the GE run script and single-session jobfiles carry
`proj_cfs`'s (`cfs`, `pACC`, one session). Change all of them.

Study copies follow the naming the run script looks for:

| template | study copy (in `code/mrs/`) |
|---|---|
| `LaBGAScore_mrs_run_osprey_<scanner>.m` | `<prefix>_mrs_s1_run_osprey_<scanner>.m` |
| `LaBGAScore_mrs_osprey_jobfile_<scanner>.m` | `<prefix>_mrs_s0_osprey_jobfile_<voxel>_<scanner>.m`, one per voxel |
| `LaBGAScore_mrs_osprey_single_sess_jobfile_<scanner>.m` | `<prefix>_mrs_s0_osprey_single_sess_jobfile_<voxel>_<scanner>.m`, one per voxel |
| any of the above, second analysis on the same voxel | the same name + `_<results_suffix>` |

## The scripts

### `LaBGAScore_prep_mrs2bids.m`

Copies each subject's (and session's) MRS acquisitions from
`sourcedata/sub-*/[ses-*/]mrs` into `BIDS/sub-*/[ses-*/]mrs`:

| vendor | one acquisition | BIDS names |
|---|---|---|
| Philips | `*_act.SDAT/.SPAR` + matching `*_ref.SDAT/.SPAR` | `<sub>[_<ses>]_acq-<voxel><acq_type>_svs.SDAT/.SPAR`, `..._ref.SDAT/.SPAR` |
| GE | one `P*.7` (water reference included) | `<sub>[_<ses>]_acq-<voxel><acq_type>.7` |

**Acquisition k becomes `voxelnames{k}`**, so `voxelnames` must be in acquisition
order. Acquisition order is taken from the **Philips series number** (the `4` in
`..._4_2_raw_act.SDAT`) or the **GE P-file number**, both compared as numbers. The
SPAR `scan_date` cannot be used: it is the exam's start time, identical for every
series. The mapping is printed for every session, by series number only, because
Philips file names contain the participant's name.

A session with more or fewer acquisitions than voxels is **skipped**, with a
warning listing each series and its voxel position (`lr/ap/cc_off_center` from
the SPAR). That happens in practice: three of 126 `proj_moodbugs_wp2` sessions
have a voxel acquired twice. Say which series to use with `series2use`:

```matlab
series2use = cell2table({'sub-RIF009','ses-01','LINS',4; ...
                         'sub-RIF009','ses-01','RINS',5}, ...
    'VariableNames',{'subject','session','voxel','series'});
```

(`session` is `''` in a single-session study.) The voxel position is the way to
decide: in `proj_moodbugs_wp2`, every LINS file has a positive and every RINS file
a negative `lr_off_center`.

Other sessions skipped with a warning: no `mrs` folder, no MRS files, an
acquisition missing one of its four Philips files, or Philips and GE files in the
same folder. All skips are summarized at the end.

Existing BIDS files are **never overwritten**. If one differs from the file that
would be copied now (or is an annex symlink whose content is not present), there
is a warning and a count in the summary. To redo a subject, remove its BIDS `mrs`
files first.

It does not call `s0`: `s0` errors unless `sourcedata`, `BIDS` and
`derivatives/fmriprep` list the same subjects, which need not hold when MRS data
are converted. It defines `rootdir`, `sourcedir` and `BIDSdir` itself, like
`prep/LaBGAScore_prep_parrec2bids.m`.

### `LaBGAScore_mrs_run_osprey_Philips.m` / `_GE.m`

Per voxel:

1. finds the study's jobfile by name (see the table above) and loads it with
   `OspreyJob`;
2. **checks the jobfile against itself**: Osprey's output folder must be
   `derivatives/osprey/<voxel>/<scanner>[/<results_suffix>]` and its stat file
   `derivatives/osprey/<voxel>/stat_<scanner>[_<results_suffix>].csv`, or it
   stops. This catches a `results_suffix`, `voxelname` or `rootdir` in the jobfile
   that disagrees with the run script — including a jobfile copied from another
   study with that study's `rootdir`;
3. writes the stat file, one row per dataset with `subject` and `session`, **from
   the list of files `OspreyJob` loaded**;
4. runs the seven Osprey modules;
5. reads `subject_names_and_excluded.tsv`, `QM_processed_spectra.tsv`, the
   `QuantifyResults` table for `quant_method` and the tissue fractions, **checks
   that all four have one row per dataset and that the subjects are those of the
   loaded files in the same order**, and writes them side by side, plus a
   `QuantificationMethod` column, to
   `secondlevel/mrs/<voxel>/OspreyTestResults_<voxel>_<scanner>[_<suffix>].xlsx`.

Before the voxel loop it runs `git annex unannex` on every `*_T1w.nii.gz` in
`BIDS`, because Osprey unzips the T1w next to itself and SPM writes the
segmentation there.

`quant_method` is `TissCorrWaterScaled` (water-scaled, tissue-corrected) or `tCr`
(ratio to total creatine). TissCorrWaterScaled can be considered the LaBGAS
default, to be agreed per study.

### The four Osprey jobfiles

Osprey's own example jobfile, adapted to the LaBGAS layout. Osprey's header text
and the author history are kept as they are; the LaBGAS parts are marked
`%LVO <date>` or `%MH <date>` in the code.

A jobfile loops over `BIDS/sub-*` (and `ses-*`) and adds a dataset only if **all**
its files exist: the metabolite file, for Philips the water reference, and
`anat/<sub>[_<ses>]_T1w.nii(.gz)`. Otherwise it prints what is missing and skips
that dataset. These file lists alone decide which datasets are analyzed; the run
script follows them.

Settings worth knowing (sections 1 and 2): `RobSpecReg` spectral registration;
the Osprey fit over 0.5–4 ppm with the default basis set and
macromolecules/lipids; `opts.UnstableWater = 1`; LCModel export and vendor-format
export on, PDF export off; segmentation of the T1w by Osprey with SPM, **not**
fMRIPrep's segmentation, which failed on a dimension mismatch with the voxel
mask (2025-01-08).

`OspreyJob` runs the jobfile in its **own** workspace, so it cannot see the run
script's variables. That is why `rootdir` is hardcoded in the jobfile, and why
`results_suffix` and `voxelname` must be set there as well.

## How the scripts hand off

| what | defined in | must agree with |
|---|---|---|
| voxel names, acquisition order | `mrs2bids` `voxelnames` | run script `voxelnames`; one jobfile per voxel with that `voxelname` |
| `acq_type` | `mrs2bids` | the jobfiles (part of every BIDS name they look for) |
| `results_suffix` | run script | the jobfile of that name — **checked** by the run script |
| `rootdir` | `s0` (`pwd`) for the run script; hardcoded in the jobfile | each other — **checked** |
| which datasets are analyzed | the jobfile | the stat file and results rows — **written from it** |
| BIDS extension case | `mrs2bids` writes `.SDAT`/`.SPAR` | the jobfiles look for `.SDAT` exactly, case-sensitively on Linux |

`results_suffix` runs a second analysis on the same voxel, e.g. `Prob_L1` for
probabilistic spectral registration with L1-norm alignment in `proj_cfs`. It
needs its own jobfile, named with the suffix and with `results_suffix` set to the
same value inside; the run script then writes to suffixed output folders and
files, leaving the default analysis untouched.

## What lands on disk

```
BIDS/sub-*/[ses-*/]mrs/                       written by mrs2bids
BIDS/sub-*/[ses-*/]anat/                      T1w unannexed by the run script; Osprey
                                              unzips it here, segments it, deletes the .nii
                                              and gzips it back (same image, new bytes)
derivatives/FilesSPM/                         SPM segmentation (c1-c3, seg8, deformation
                                              field) per T1w, shared by all voxels and
                                              scanners; reused if already there
derivatives/osprey/<voxel>/
    stat_<scanner>[_<suffix>].csv             subject/session per dataset (run script)
    <scanner>[/<suffix>]/                     Osprey output folder:
        <jobfile name>.mat                    the Osprey container
        QM_processed_spectra.tsv/.json        quality metrics
        QuantifyResults/                      metabolite estimates per method
        SegMaps/, VoxelMasks/                 segmentation and voxel masks
        LCModelFiles/, SDATFiles/             exports (opts.saveLCM, opts.saveVendor)
        subject_names_and_excluded.tsv/.json
        SummaryMRSinMRS.md, LogFile.txt
secondlevel/mrs/<voxel>/
    OspreyTestResults_<voxel>_<scanner>[_<suffix>].xlsx
```

## Dependencies

- **[Osprey](https://github.com/schorschinho/osprey)** on the MATLAB path with
  subfolders. The LaBGAS clone is `/data/master_github_repos/osprey`, at Osprey
  2.5.0 (commit `6dcf566`, January 2024); the Osprey logs of the `proj_cfs` and
  `proj_moodbugs_wp2` results all record Osprey 2.5.0.
- **SPM12** on the path without subfolders, used by `OspreyCoreg`/`OspreySeg`.
- **git-annex** on the system path (the run script's unannex step).
- `s0`: the run scripts call `<study_prefix>_prep_s0_define_directories`
  ([`prep/README.md`](../prep/README.md)), so `derivatives/fmriprep` must exist and
  list the same subjects as `sourcedata` and `BIDS`. `mrs2bids` does not.

`DEPENDENCIES.md` at the repo root is the generated, authoritative record.

## Privacy: SPAR files hold names and dates of birth

`mrs2bids` copies the raw files **unchanged**. A Philips `.SPAR` is a text header
whose `patient_name` and `patient_birth_date` fields hold the participant's real
name and date of birth; GE P-file headers hold similar fields. Philips also puts
the participant's name in the exported **file names** in `sourcedata` (which is
kept off GIN); `mrs2bids` renames the files but cannot rename what is inside
them.

Because SPARs are text, DataLad stores them **in git, not the annex**. Once a
`BIDS` subdataset holding them is saved and pushed, they are in the remote's
history and cannot be removed without rewriting it. In `proj_cfs` (222 SPARs) and
`proj_moodbugs_wp2` (504), they are on GIN, in private repositories.

De-identification (`PhilipsDeIdentify`, `GEDeIdentify`) was tried in `mrs2bids`
and turned off because it caused errors in `OspreyLoad`. Until that is solved,
decide where `BIDS/*/mrs` may be pushed **before** the first `datalad save` of a
new study's MRS data.

## Using a repeated acquisition

When a voxel was acquired twice and the other acquisition should be used, switch
that session in `BIDS` and rerun the voxel into a **new results folder**, so the
old results stay for comparison. The example below is the end-to-end test run
([details](VALIDATION.md#using-a-repeated-acquisition)). Run nothing else in the
project meanwhile, and run each `git`/`datalad` command from inside the subdataset
shown.

1. **Replace the session's files in `BIDS`.** `.SDAT` and `.SPAR` files are under
   100 KB, so they are in git, not the annex.
   ```
   cd BIDS
   git rm sub-RIF009/ses-01/mrs/sub-RIF009_ses-01_acq-LINSpress_*
   ```
   Set `series2use` in the study's `mrs2bids` copy, one row for **every** voxel
   of that session (here LINS 6, RINS 5), and run it from the project root. It
   prints `LINS <- series 6`; the other voxel's files are identical and left
   alone. Then, inside `BIDS`:
   ```
   datalad save -m "sub-RIF009 ses-01 LINS: repeat, series 6" sub-RIF009/ses-01/mrs
   ```
   (`datalad save -d BIDS <path>` from the project root errored in the test.)
2. **New results folder.** Copy the voxel's jobfile to
   `<prefix>_mrs_s0_osprey_jobfile_<voxel>_<scanner>_<suffix>.m` and set
   `results_suffix = '<suffix>'` in it **and** in the run script; set the run
   script's `voxelnames` to that voxel only. Results go to
   `derivatives/osprey/<voxel>/<scanner>/<suffix>/`, `stat_<scanner>_<suffix>.csv`
   and `OspreyTestResults_<voxel>_<scanner>_<suffix>.xlsx`.
3. **Unlock the segmentation cache.** Without this the run fails in `OspreySeg`
   (verified). Unlocking copies the content into the working tree: 3.8 GB for
   `proj_moodbugs_wp2`.
   ```
   cd derivatives
   git annex unlock FilesSPM
   ```
4. **Run the voxel** with the study's run script. It reprocesses every dataset of
   that voxel but reuses the segmentation (5 min against 18 for the 4 test
   datasets). If a run fails, delete what it left
   before retrying: unzipped `*.nii` in `FilesSPM`, an unzipped `*_T1w.nii` in
   `BIDS/.../anat`, the new `<suffix>` folder and its `stat` file.
5. **Compare** the session's row in the old and new spreadsheets: the `QC.*`
   columns (`Cr_SNR`, `Cr_FWHM`, `water_FWHM`, `relResA`) and the metabolites of
   interest. If the original acquisition is better after all, `git revert` the
   `BIDS` commit from step 1 and delete the new results.
6. **Restore what Osprey rewrote, then save only the new results.** Osprey
   re-gzips the `FilesSPM` maps and the `BIDS` T1w: same images, new bytes, so
   saving them would store all of them a second time for nothing.
   ```
   cd derivatives
   git checkout -- FilesSPM
   git annex lock FilesSPM
   datalad save -m "<voxel> rerun, <session> repeat" osprey/<voxel>/<scanner>/<suffix> osprey/<voxel>/stat_<scanner>_<suffix>.csv
   cd ../BIDS
   git reset -q -- 'sub-*/ses-*/anat/*_T1w.nii.gz'
   git checkout -- 'sub-*/ses-*/anat/*_T1w.nii.gz'
   ```
   The last two undo the run script's `git annex unannex` (single-session
   studies: `sub-*/anat/*_T1w.nii.gz`). Afterwards `git status` is clean in both
   subdatasets, and no annex content is missing.

The new results then sit beside the old ones. Which set the paper uses is the
study's decision; record it in the study's `CLAUDE.md`.

## Known limitations and traps

Established by reading the code and, where stated, by running it.

### Fixed on 2026-11-30

An audit fixed nine defects in the templates, the worst being subject labels that
could land on another subject's results. **Study copies made before that date still
carry them: take fresh copies from the repo.** No study needs a rerun because of
these fixes. The defects, their effect on past results and how the fixes were tested
are in [`VALIDATION.md`](VALIDATION.md#fixed-on-2026-11-30).

One defect (#6) did decide which data were used. In four sessions one voxel was
acquired twice and the old `mrs2bids` used the **first** acquisition, ignoring the
repeat:

| study | session | voxel | series used | series ignored |
|---|---|---|---|---|
| `proj_moodbugs_wp2` | sub-RIF009 ses-01 | LINS | 4 | 6 |
| `proj_moodbugs_wp2` | sub-RIF014 ses-01 | RINS | 7 | 8 |
| `proj_moodbugs_wp2` | sub-RIF030 ses-02 | LINS | 4 | 6 |
| `proj_cfs` | sub-0081 | pACC | 4 | 5 |

The hemisphere labels are right (checked against `lr_off_center`), and in sub-0081
both acquisitions are complete and at the same position. Whether the first or the
repeat should have been used is a quality decision for each study; if a repeat is
preferred, follow [Using a repeated acquisition](#using-a-repeated-acquisition).

### Remaining

- **`git annex unannex` modifies `BIDS`.** The run script unannexes every T1w on
  every run. Osprey unzips each T1w next to the original and, after segmentation,
  gzips it back over the `.nii.gz` and deletes the `.nii`. The unannex is
  required: on a locked (read-only) annex file that gzip fails. The re-gzipped
  file decompresses to the identical image but has different bytes. Do not
  `datalad save` `BIDS` while a run is going, and afterwards restore rather than
  save the T1w (step 6 of [Using a repeated acquisition](#using-a-repeated-acquisition)).
- **Segmentation is cached in `derivatives/FilesSPM`**, keyed by T1w file name
  only. `OspreySeg` reuses it when `<T1w>_seg8.mat` is there instead of
  segmenting again, so after replacing a subject's T1w, delete that subject's
  `FilesSPM` files first.
- **Re-running a saved study fails on a locked `FilesSPM`.** On the reuse path
  `OspreySeg` gunzips the maps and gzips them back over the originals; once
  `derivatives` is saved they are read-only annex files, and the run stops with
  *"Could not open file ...transformation_field.nii.gz for writing"*. Verified
  on 2026-11-30. `git annex unlock FilesSPM` first (step 3 of
  [Using a repeated acquisition](#using-a-repeated-acquisition)).
- **Re-running into an existing folder.** When the output folder already holds
  an Osprey container of the same name, `OspreyJob` asks interactively whether to
  overwrite it, which a headless run cannot answer. Use a new `results_suffix`.
- **GE P-file numbers wrap around** to low numbers after the highest one; a
  session straddling that would be ordered wrongly. The printed mapping shows it.
- **Philips file names must end in `_<series>_<subseries>_raw_act`** for
  `mrs2bids` to order more than one acquisition; otherwise it stops and says so.
- **No Siemens template**, and only unedited PRESS has been used in LaBGAS.
