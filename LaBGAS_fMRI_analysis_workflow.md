# LaBGAS fMRI analysis workflow

**NOTE:** this can be considered the default LaBGAS fMRI analysis workflow from scanner to paper, based on the example of the Discoverie and Erythritol_4a projects, but there may obviously be study- or project-specific deviations from this default. Discuss this thoroughly with the project team before you start organizing your data with DataLad and other tools!

## Contents

- [Before you start](#before-you-start)
- [Data storage](#data-storage)
- [DICOM to NIfTI conversion \& BIDS organization](#dicom-to-nifti-conversion--bids-organization)
- [Set up QC and preprocessing pipeline](#set-up-qc-and-preprocessing-pipeline)
- [Quality control](#quality-control)
- [Preprocessing](#preprocessing)
- [Choroid plexus segmentation with chp-seg (optional)](#choroid-plexus-segmentation-with-chp-seg-optional)
- [Creating events.tsv files (and a phenotype file)](#creating-eventstsv-files-and-a-phenotype-file)
- [Smoothing](#smoothing)
- [Clean up sourcedata to save space (optional)](#clean-up-sourcedata-to-save-space-optional)
- [First-level analysis](#first-level-analysis)
- [Second-level analysis](#second-level-analysis)
- [Publish your dataset on GIN and/or Github](#publish-your-dataset-on-gin-andor-github)

## Before you start

### 1. Connect to the LaBGAS Linux server on your computer

Follow the instructions in [*Getting started with the LaBGAS Linux server*](https://docs.google.com/document/d/1b0O2832DlddN33IEn3fa8i_DXvzfJR7SfKWMZoJyoL0/edit?usp=drive_link), or mail [linuxteam.gbiomed@kuleuven.be](mailto:linuxteam.gbiomed@kuleuven.be) (or, better, create a ticket via the ICTS helpdesk) with Lukas in cc, to request access to the server if you do not have it yet.

### 2. Decide how you will run scripts and publish reports

There are two ways to run the analysis scripts, and **headless is now the default**. Read this section once; it decides how your report figures come out.

| | **Headless (default)** | **Interactive X2go** |
|---|---|---|
| What it is | MATLAB with no display at all, started from the terminal | MATLAB in a graphical session on the server |
| Figure resolution | 72 dpi | 96–144 dpi, i.e. **sharper** |
| Figure size | Not limited by any screen | Limited by your X2go window |
| Long runs | Survives logout, no window to keep open | Dies if the session drops |
| Needs X2go set up correctly | No | Yes — see step 2b |
| Use it for | Everything, by default | Final figures for a paper; interactive debugging |

**Use headless unless you specifically want higher-resolution figures.** It is simpler, it does not depend on anyone's display settings, and it cannot produce the "same script, different-looking report for two people" problem. The one thing you give up is pixel density: headless MATLAB reports a fixed 1024 × 768 screen at **72 dpi**, so a 12 × 7.5 inch figure is written at 864 × 540 px, where a 120 dpi X2go session would write the same figure at 1440 × 900 px.

Note what headless does **not** cost you: **figure size is not capped by the virtual screen**. Without a display, `publish` *prints* figures rather than screen-capturing them, so a figure larger than 1024 × 768 px comes out at full size. Per-subject density grids, which are grown to keep every panel legible, routinely come out at 1440 × 2160 px headless.

#### 2a. Running headless

Use the wrapper in `LaBGAScore/clean`:

The examples use the wrapper's full path, which works as pasted. To type just
`labgascore_run_headless.sh`, put its folder on your `PATH` once, in `~/.bashrc`,
then open a new shell:

```bash
export PATH="/data/master_github_repos/LaBGAScore/clean:$PATH"
```

Without that, the short name fails with `command not found`.


```bash
/data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
    -s proj_secondlevel_m1_s0_a_set_up_paths_always_run_first \
    proj_secondlevel_m1_s4_prep_2_load_image_data_and_save
```

A whole chain, checking that each script actually wrote its results, and left running after you log out:

```bash
setsid nohup /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_xxx \
    -p /data/master_github_repos/LaBGAScore \
    -p /data/proj_xxx/code \
    -s proj_secondlevel_m1_s0_a_set_up_paths_always_run_first \
    -s proj_secondlevel_m1_s2_prep_1_set_conditions_contrasts \
    -a data_objects.mat -a contrast_data_objects.mat -a - \
    proj_secondlevel_m1_s4_prep_2_load_image_data_and_save \
    proj_secondlevel_m1_s5_prep_3_calc_univariate_contrasts \
    proj_secondlevel_m1_s6_prep_3a_run_second_level_regression \
    > run.log 2>&1 < /dev/null &
```

- `-d` is **required** and must be the superdataset root: `prep_s0_define_directories` derives every path from `pwd`, so running from elsewhere silently points the analysis at the wrong tree.
- `-s` runs your setup scripts in order; at least one must define `htmlsavedir`. Repeat it for `prep_1`, `prep_1b`, and so on.
- `-a` gives the expected output of the correspondingly numbered script (`-` where there is nothing to check). See "Why the artefact check matters" below.
- `-p` / `-P` put things on the MATLAB path if your `startup.m` does not already (`-P` prepends without `genpath`, which is what SPM12 wants). Typically `-P /opt/KUL_apps/spm12` plus one `-p` each for CanlabCore, LaBGAScore, the CANlab_help_examples fork and your study's `code` subdataset; a missing one shows up as `Unrecognized function or variable` in the report.
- **All options must come before the script names.** Anything after the first script name is treated as another script; the wrapper refuses obvious mistakes rather than running the wrong thing.
- `-h` prints the full option list.

Run `LaBGAScore_run_reports` directly if you are already inside MATLAB:

```matlab
results = LaBGAScore_run_reports({'script_one' 'script_two'}, htmlsavedir, ...
              'artefacts', {'data_objects.mat' []});
if ~all(results.ok), error('%d report(s) failed', sum(~results.ok)); end
```

##### Why the artefact check matters

**`publish` catches a script's error into the HTML and then returns normally.** A run that died halfway is, to the calling code, indistinguishable from one that succeeded: no exception, exit status 0. Chains of scripts have repeatedly appeared to complete while a script had in fact crashed — often on an option variable that only exists in some configurations, and sometimes after an hour of computation but *before* anything was saved.

`LaBGAScore_run_reports` therefore reads each report back and fails on it, and `-a` additionally asserts that the results file exists. Always pass `-a` for the scripts that save something. Without it, a report that is clean but empty still counts as success.

It detects failure from the report *markup* (`<pre class="codeoutput error">`), not by searching the report text for phrases like "Error in". Those phrases appear in ordinary comments, which `publish` renders as prose — a text search reports failures for scripts that ran perfectly.

##### If you write your own command instead

```bash
matlab -nodisplay -nosplash -r "try, run('myscript.m'); catch e, disp(getReport(e)); exit(1); end, exit(0)" < /dev/null
```

Two traps, both of which will waste your time:

- **`matlab -batch` cannot publish.** It fails with *"Unable to run the `publish` function, because it is not supported for this ..."*. Use `-nodisplay` with `-r`.
- **Redirect stdin from `/dev/null`.** With `-r`, MATLAB keeps reading commands from stdin afterwards; with a closed pipe it can exit before running anything at all, which looks like a silent no-op.

#### 2b. Setting up X2go, if you want higher-resolution figures

Only needed if you choose the interactive route. `publish` then **captures figures from the screen**, so your display settings decide how figures come out, and mismatched settings are why the same script can produce different-looking reports for two people.

Two settings matter, and they trade against each other:

- **Window size** — how many pixels are available.
- **Display DPI** (*Session preferences > Input/Output > "Set display DPI"*) — how those pixels convert to inches. Figure sizes are specified in inches, because MATLAB font sizes are in points (1 pt = 1/72 inch), so **raising the DPI shrinks the figure you can produce** at a given window size. High DPI makes menus comfortable and figures small.

The analysis scripts target a **12 × 7.5 inch** figure, which needs `12 × DPI` by `7.5 × DPI` pixels of window. Find your screen and use these settings:

| Your screen | X2go window | Set display DPI | Figure in report | Still works up to |
|---|---|---|---|---|
| 1366 × 768 laptop | fullscreen / maximum available | **96** | 1152 × 720 px | 96 (at the limit) |
| 1600 × 900 laptop | fullscreen / maximum available | **96** | 1152 × 720 px | 112 |
| 1920 × 1080 | fullscreen, or custom ≥ 1470 × 960 | **120** | 1440 × 900 px | 135 |
| 2560 × 1440 or larger | fullscreen | **144** | 1728 × 1080 px | 180 |
| 3440 × 1440 ultrawide, half width | custom ≈ 1720 × 1400 | **133** | 1596 × 998 px | 140 |

Set the value in the **"Set display DPI"** column; that is the single number to type. The last column is only there in case your window ends up smaller than assumed — anything at or below it still produces the full-size figure.

Why the recommended DPI is not simply the lowest that works: **as long as the target fits, a higher DPI is better.** The figure stays 12 × 7.5 inches either way, so it stays comparable with everyone else's, but it is captured at more pixels and is therefore sharper in the report — and on-screen text is more comfortable to work with. The only cost is that a higher DPI needs a bigger window.

Rules of thumb:

- **On a laptop, use fullscreen or "maximum available" and leave DPI at 96.** A small window at high DPI is the one combination that cannot produce a usable figure.
- **"Custom" width and height only set the size the session *starts* at.** If you drag the X2go window afterwards, the session resizes with it, and the new size is what `publish` captures. What counts is the window size at the moment you run the script.

To check your own session rather than read from the table:

```matlab
LaBGAScore_check_display        % from LaBGAScore/clean
```

It reports what your session can currently produce, whether it meets the target, and — if not — both fixes (lower the DPI to a stated value, or enlarge the window to a stated size). Run it once after changing your X2go settings.

If your session is too small, nothing breaks: `plugin_set_figure_size` scales the figure down proportionally, so the aspect ratio is always correct and nothing is cropped. The figure is simply smaller than a colleague's, and text looks relatively larger. `LaBGAScore_prov_publish` records your screen size, DPI and the resulting figure dimensions in every report, so such differences are visible afterwards instead of merely puzzling.

### 3. Study the following documents

Use the learning resources in them to familiarize yourself with the tools we will be using. These three live on the LaBGAS Google Drive, so they need LaBGAS access — this repo is public, and the links will not resolve for readers outside the lab:

1. [*Getting started with the LaBGAS Linux server*](https://docs.google.com/document/d/1b0O2832DlddN33IEn3fa8i_DXvzfJR7SfKWMZoJyoL0/edit?usp=drive_link)
2. [*Getting started with Git, Github, GIN, and DataLad*](https://docs.google.com/document/d/1Cy5ER-6-5EYDJcq4P1M95hjow1dGCrismUrUNOzxQIs/edit?usp=drive_link)
3. [*Getting started with BIDS, mriqc, and fmriprep*](https://docs.google.com/document/d/1VMJX20-4XREYsI1ClVGm7FP8dyh8_fQ7YN9MW2K6TBY/edit?usp=drive_link)

### 4. Take an fMRI course/tutorials which focuses on SPM

For example:

1. [Principles of fMRI](https://www.youtube.com/channel/UC_BIby85hZmcItMrkAlc8eA) (Tor Wager, Martin Lindquist)
2. Andrew Jahn
   - [Andy's Brain Blog](https://www.andysbrainblog.com/)
   - [Andy's Brain Book](https://andysbrainbook.readthedocs.io/en/latest/#)
3. [Designing and analysing fMRI experiments](https://ucl.podia.com/view/courses/designing-and-analysing-fmri-experiments/1228405-week-0-getting-started/3741966-welcome) (UCL)

### 5. Familiarize yourself with Matlab, SPM, and CANlab tools

1. [Matlab learning resources](https://matlabacademy.mathworks.com/?s_tid=pl_learn)
2. [Tutorials with Matlab live scripts](https://canlab.github.io/tutorials/)
3. [Walkthroughs](https://canlab.github.io/walkthroughs/)

The server's SPM12 does not run with SPM's own defaults: see [the lab's edits to the shared SPM defaults](#the-labs-edits-to-the-shared-spm-defaults).

### 6. Configure your Git identity

Follow [these instructions](http://handbook.datalad.org/en/latest/intro/installation.html#initial-configuration) in the Datalad Handbook.

**NOTE:** it is recommended (but not compulsory) to use the same username and e-mail as the one you use for your Github and GIN accounts!

### 7. Set up Claude Code with the MATLAB Agentic Toolkit (required)

Every lab member using Claude Code is expected to have this set up. MathWorks' **[MATLAB Agentic Toolkit](https://github.com/matlab/matlab-agentic-toolkit)** lets it run and check MATLAB code directly (execute a script, run `checkcode`, run unit tests, list your installed toolboxes) instead of only reading it. This is per-person setup — the MCP server is a native binary tied to your own MATLAB install and OS, so there is nothing to pull from this repo; run the following once on your own machine.

1. **Install the MCP server.** From MATLAB, run:

   ```matlab
   setupAgenticToolkit("install")
   ```

   This downloads the server, points it at your local MATLAB installation, and registers it with Claude Code (and any other supported agent it detects) automatically.

2. **Add the skills marketplace and the required base group:**

   ```bash
   claude plugin marketplace add "https://github.com/matlab/matlab-agentic-toolkit"
   claude plugin install matlab-core@matlab-agentic-toolkit
   ```

3. **Add the skill groups relevant to LaBGAS work.** Install only what you need — MathWorks' own guidance is that installing every group makes Claude less reliable at auto-triggering the right skill. For our scripting/toolbox/parallel-computing-heavy MATLAB workflow, add:

   ```bash
   claude plugin install matlab-data-import-and-analysis@matlab-agentic-toolkit
   claude plugin install matlab-software-development@matlab-agentic-toolkit
   claude plugin install parallel-computing@matlab-agentic-toolkit
   ```

   - `matlab-data-import-and-analysis` — tables/timetables, useful for behavioral and covariate data.
   - `matlab-software-development` — toolbox packaging, dependency analysis, performance/memory optimization; pairs with this repo's own `clean/LaBGAScore_dep_*.m` tooling.
   - `parallel-computing` — `parfor`/cluster/GPU setup; pairs with `clean/LaBGAScore_smart_parallel_pool_setup.m` and the bootstrapping/permutation-heavy second-level scripts.

   Skip the domain-specific groups that don't apply here (aerospace, automotive, RF/wireless, robotics, signal processing/audio, hardware test-and-measurement, etc.).

4. Choose the **global** or **per-user** scope when prompted, not per-project — the MCP server config lives outside this repo either way.

Troubleshooting and the full skill catalogue are in the toolkit's own [`Configuration_and_Troubleshooting.md`](https://github.com/matlab/matlab-agentic-toolkit/blob/main/Configuration_and_Troubleshooting.md) and [`skills-catalog/README.md`](https://github.com/matlab/matlab-agentic-toolkit/blob/main/skills-catalog/README.md).

### 8. Set your MATLAB parallel settings (once)

The server has 32 physical cores and is shared, so every lab member uses the same parallel settings. In the MATLAB desktop on the server, with LaBGAScore on your path, run once:

```matlab
LaBGAScore_set_parallel_profile
```

It sets your `local` profile to at most 24 workers per pool, and pools MATLAB starts by itself (a `parfor` without a pool) to 12. Run it again after a MATLAB upgrade, since settings are stored per release. Not under `matlab -batch`: settings changed there are not saved.

Our scripts then size their pools with `clean/LaBGAScore_smart_parallel_pool_setup.m`: 75% of the profile (18 workers), fewer when other people's pools are already running on the server.

## Data storage

### 1. Export your sourcedata and logfiles

From the scanner patient database/stimulus PC to your external hard disk, or to `E:\Export` on the scanner PC, immediately after scanning.

### 2. Transfer your sourcedata and logfiles

To the root folder for your project/study on the LaBGAS J-drive, from your external hard disk (on your own PC) or directly from `E:\Export` on the stimulus (not scanner) PC using WinSCP (choose the LaBGAS export configuration), sticking to BIDS-compliant subject naming and the folder structure of the project.

**NOTE:** the E-drive on the scanner PC is tiny (10GB) and can be finicky — it complains about being 90% full even when it is still well below 90%, preventing you from exporting to that drive! This can be prevented by:

1. cleaning the E-drive after copying to the J-drive, and/or getting rid of old stuff from other people who have not cleaned up their stuff;
2. exporting all your scans in one go after you completed them all, rather than doing interim exports during scanning — but if one of them has more than 16384 slices, the export of all of them will fall back to classic DICOM rather than the more convenient enhanced DICOM format!

Hence, always take your external hard drive with you as a fallback option!

**NOTE:** root folders for new projects on the J-drive need to be created by Lukas, and access needs to be assigned to team members by IT.

### 3. Create the corresponding root directory for your project or study under `/data` on the LaBGAS server as a DataLad superdataset

We use the [`datalad create`](http://docs.datalad.org/en/stable/generated/man/datalad-create.html) command:

```bash
cd /data
datalad create --description "superdataset for discoverie WP4 on LaBGAS server" -c text2git proj_discoverie
```

#### Adapt the superdataset configuration

This is done to prevent datalad from storing anything in `/code` subdirs, as well as files with a specific extension and small files, in the superdataset and its subdatasets in git-annex rather than git — see [this section](http://handbook.datalad.org/en/latest/basics/101-123-config2.html#gitattributes) of the Datalad handbook.

```bash
cd /data/proj_discoverie
nano .gitattributes
```

Add the following lines:

```
**/code/** annex.largefiles=nothing
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save the file, press enter, then `Ctrl+X` to exit the nano editor.

Save this change to the superdataset:

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

#### Create a .gitignore file

This is done to keep certain files/directories completely out of git or git-annex, such as temp, work, or log directories, to prevent them from clogging the repos and keep the dataset lightweight!

```bash
cd <superdataset>   # do not stay in the .git subfolder
nano .gitignore
```

```
KUL_LOG/**
work/**
```

`Ctrl+O` to save the file, press enter, then `Ctrl+X` to exit the nano editor.

Save this change to the superdataset:

```bash
datalad save -m "created .gitignore file"
```

### 4. Create the sourcedata subdirectory as a subdataset

```bash
cd /data/proj_discoverie
datalad create --description "sourcedata subdataset for discoverie WP4 on LaBGAS server" -c text2git -d . sourcedata
```

#### Adapt the subdataset configuration

Same rationale as for the superdataset above — see [this section](http://handbook.datalad.org/en/latest/basics/101-123-config2.html#gitattributes) of the Datalad handbook.

```bash
cd /data/proj_discoverie/sourcedata
nano .gitattributes
```

Add the following line:

```
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save the file, press enter, then `Ctrl+X` to exit the nano editor.

Save this change to the subdataset, and one level higher to the superdataset:

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

#### Create a .gitignore file in sourcedata

This is done to keep certain files/directories completely out of git or git-annex, such as DICOM and DICOMDIR files, to prevent them from clogging the repos and keep the dataset lightweight!

DICOMDIR can always be gitignored; ignoring DICOMs is optional, but a good idea if you have a lot of classic DICOM files (which we try to avoid, but is unavoidable in case of longer runs and/or shorter TRs, as there is a maximal number of volumes per run that can be stored as Philips enhanced DICOM, our default format).

```bash
cd sourcedata   # do not stay in the .git subfolder
nano .gitignore
```

```
**/DICOM
**/DICOMDIR
```

`Ctrl+O` to save the file, press enter, then `Ctrl+X` to exit the nano editor.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "created .gitignore file"
```

### 5. Copy your subject directory from the J-drive to the sourcedata directory on the server

**NOTE:** if you know from your notes during scanning (which should be summarized in the first "scanning" sheet of your `trouble_in_paradise.xlsx` file, see below) that you will exclude an entire subject at this stage because too much went wrong during scanning, simply do not copy it over to the server!

#### Option a

1. Make the `/data` directory on the server accessible as a network drive in your Windows system, following the instructions in [*Getting started with the LaBGAS Linux server*](https://docs.google.com/document/d/1b0O2832DlddN33IEn3fa8i_DXvzfJR7SfKWMZoJyoL0/edit?usp=drive_link).
2. Copy the Windows way.
3. Record this change using the [`datalad save`](http://docs.datalad.org/en/stable/generated/man/datalad-save.html) command:
   - in the subdataset:

     ```bash
     cd /data/proj_discoverie/sourcedata
     datalad save -m "copied sourcedata for sub-KUL002 from LaBGAS J-drive on KU Leuven server"
     ```

   - in the superdataset:

     ```bash
     cd /data/proj_discoverie
     datalad save -m "added sub-KUL001 to sourcedata subdataset"
     ```

#### Option b

1. Mount the LaBGAS J-drive in the server's Linux filesystem:

   ```bash
   sudo gbiomed-mount J-drive
   ```

   The J-drive is now accessible in your Linux filesystem under `/media/<your u-number>/J-Drive`.

2. [Copy in your Linux terminal using the rsync command](https://linux.die.net/man/1/rsync):

   ```bash
   rsync -a --chmod=g+w /media/u0115135/J-drive/GBW-0264_TARGID-Brain-Gut-Axis/0018_proj-moodbugs/proj-moodbugs_wp4/sourcedata/sub-INF007 /data/proj_moodbugs/proj_moodbugs_wp4/sourcedata/.
   ```

   *(if you want a specific folder from within a subject, just copy the directory you want, e.g. `J:\GBW-0264_TARGID-Brain-Gut-Axis\0018_proj-moodbugs\proj-moodbugs_wp4\sourcedata\sub-INF001\ses-01\PET\` — make sure all slashes are forward slashes; this is where it ends up on the server: `/data/proj_moodbugs/proj_moodbugs_wp4/sourcedata`)*

   **NOTE:** there's a space between your subject folder and the `/data/...` destination directory.

   **NOTE:** we prefer the `rsync` command here over the more common `cp` command, as it has an option (`--chmod`) that lets you set permissions correctly while copying, and only copies over files not yet present in the destination.

   **TIPS:**
   - if you want to copy an entire directory with subdirectories, add the `-r` flag to the rsync command (`rsync -ar`);
   - if you want to perform a dry run of your copy (i.e. no changes made), add the `-n` flag to the rsync command (`rsync -an`).

   Save to the subdataset:

   ```bash
   cd /data/proj_moodbugs/proj_moodbugs_wp4/sourcedata
   datalad save -m "copied sourcedata for sub-INF007 from LaBGAS J-drive on KU Leuven server"
   ```

   Save the change to the subdataset to the superdataset:

   ```bash
   cd /data/proj_moodbugs/proj_moodbugs_wp4
   datalad save -m "sourcedata subdataset: copied sourcedata for sub-INF003 from LaBGAS J-drive on KU Leuven server"
   ```

**NOTE #1:** in either scenario, do NOT copy your DICOMDIR file over (or delete it after copying it to the server), as it causes trouble in the next step! In case you still do this, `**/DICOMDIR` in your `.gitignore` file (see above) prevents it from clogging the git(-annex) repo.

**NOTE #2:** if you have multiple sessions (for example two study visits), organize your sourcedata in separate folders per session (`ses-01`, or a name for your session).

### 6. Check your DICOMs using fsleyes

File > Add from DICOM > select DICOM directory (but do not open it), choose the scan(s) you want to open from the menu (all of them in one go is easiest — fsleyes allows you to toggle them on and off one by one), and click Open.

**NOTE:** MRIcroGL is a good alternative to fsleyes!

- Log any abnormalities in your `trouble_in_paradise.xlsx` file in your superdataset directory at this and any previous or following QC step (including at the scanner)! [Here](https://www.dropbox.com/s/jwgqn2fter3bb7z/trouble_in_paradise.xlsx?dl=0) is an example of such a file (on a messy dataset that can still be improved — no tab for abnormalities during scanning yet).
- If you are certain you have to **exclude the entire subject** at this early stage of processing (for example because of incomplete brain coverage in all scans, or in the structural scan):
  - create a new subdirectory `sourcedata/off_study`;
  - move your entire subject directory there;
  - save the change to your datalad sub- and superdataset — see [instructions](http://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#moving-files-from-or-into-subdirectories) about moving files/folders.
- If you think you may have to **exclude certain runs**:
  - do not do anything yet (moving, renaming, deleting, etc. raw DICOMs is a bad idea);
  - proceed and check again after DICOM-to-NIfTI conversion.

### 7. Zip your DICOMs on the J-drive

Use 7-zip with these settings, and delete the unzipped files afterwards.

## DICOM to NIfTI conversion & BIDS organization

**NOTE:** we use (a) the non-nested data organization option (i.e. other subdatasets, including sourcedata, derivatives, etc., are NOT nested within the BIDS subdataset — each subdirectory is a datalad subdataset under the root directory/superdataset), and (b) a derivatives subdirectory with one subdirectory per pipeline, as described [here](https://bids-specification.readthedocs.io/en/stable/02-common-principles.html#storage-of-derived-datasets), with each pipeline subdirectory NOT being a datalad subdataset itself, just a subdirectory of the derivatives subdataset.

### 1. Create the code subdirectory as a subdataset

```bash
cd /data/proj_discoverie
datalad create --description "code subdataset for discoverie project on LaBGAS server" -c text2git -d . code
```

Adapt the subdataset configuration:

```bash
cd /data/proj_discoverie/code
nano .gitattributes
```

Change as follows:

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
** annex.largefiles=nothing
```

`Ctrl+O` followed by enter to save, `Ctrl+X` to close nano.

Save this change to the subdataset:

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

We use a fixed structure for the code directory across all projects — for now, we need the subdirectory `prep`:

```bash
mkdir prep
```

#### Make the git (annex) repo writable by our user group

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

### 2. Download KUL_dcm2bids.sh from Github in the code subdataset using the datalad download-url command

**NOTE:** you need the raw file URL — see [this Neurostars thread](https://neurostars.org/t/datalad-download-url-failing-to-download-scripts-from-github-correctly/20353).

```bash
cd /data/proj_discoverie/code
datalad download-url -m "downloading KUL_dcm2bids.sh from Github" -d . --path=prep/KUL_dcm2bids.sh https://raw.githubusercontent.com/treanus/KUL_NIS/master/KUL_dcm2bids.sh
```

Save this modification of the subdataset to your superdataset:

```bash
cd /data/proj_discoverie
datalad save -m "downloaded KUL_dcm2bids.sh from Github into code/prep"
```

### 3. Create the BIDS subdirectory as a subdataset

Output of `KUL_dcm2bids.sh` (.nii.gz images, BIDS-compliant) will be written here.

```bash
datalad create --description "BIDS subdataset for discoverie project" -c text2git -c bids -d . BIDS
```

#### Adapt the subdataset configuration

```bash
cd /data/proj_discoverie/BIDS
nano .gitattributes
```

Modify as follows:

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
.bidsignore annex.largefiles=nothing
CHANGES annex.largefiles=nothing
README annex.largefiles=nothing
code/** annex.largefiles=nothing
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save the file, followed by enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

From the BIDS folder:

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

#### Create a .gitignore file in BIDS

This is done to keep certain files/directories completely out of git or git-annex, such as temp, work, or log directories, to prevent them from clogging the repos and keep the dataset lightweight!

```bash
cd ..
nano .gitignore
```

```
tmp_dcm2bids/**
sourcedata/**
derivatives/**
```

`Ctrl+O` to save the file, followed by enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "created .gitignore file"
```

### 4. Run KUL_dcm2bids.sh wrapped in a datalad run command

#### Create your sequences.txt file

```bash
cd /data/proj_discoverie
mkdir study_config
```

Follow the instructions in [*Getting started with BIDS, mriqc, and fmriprep*](https://docs.google.com/document/d/1VMJX20-4XREYsI1ClVGm7FP8dyh8_fQ7YN9MW2K6TBY/edit?usp=drive_link).

#### Run the command

`KUL_dcm2bids.sh` is a shell script, so unlike the Matlab scripts later in this workflow it can be wrapped in a `datalad run` command:

```bash
cd /data/proj_moodbugs/proj_moodbugs_wp4
datalad run -m "run KUL_dcm2bids.sh on sub-INF003" --input "sourcedata/sub-INF003/*" --output "BIDS/sub-INF003/*" "KUL_dcm2bids.sh -d sourcedata/sub-INF003 -p INF003 -c study_config/sequences.txt -v"
```

**NOTE #1:** if you have multiple sessions (for example two study visits), organize your sourcedata in separate folders per session (`ses-01`, or a name for your session), and run `KUL_dcm2bids.sh` per session using the following command:

```bash
datalad run -m "run KUL_dcm2bids.sh on sub-INF003 session 1" --input "sourcedata/sub-INF003/ses-01/*" --output "BIDS/sub-INF003/ses-01/*" "KUL_dcm2bids.sh -d sourcedata/sub-INF003/ses-01 -p INF003 -c study_config/sequences.txt -v"
```

**NOTE #2:** if `KUL_dcm2bids.sh` runs correctly (zero exit code in Linux terms), the `datalad run` command will automatically perform a `datalad save` to the subdataset and the superdataset, leaving your working tree clean upon a `datalad status -r`! Cool stuff!

**NOTE #3:** if you have an appropriately named study-specific [`*_events.tsv`](https://bids-specification.readthedocs.io/en/stable/04-modality-specific-files/05-task-events.html) file at this stage already, and place it in your `study_config/` directory under your superdataset, the script will copy it to the right place in the BIDS subdataset if you add the `-e` flag to the above command! This may also work for subject- or run-specific events.tsv files, but that has not been tested yet. See below for more about events.tsv files.

**NOTE #4:** `KUL_dcm2bids.sh` leaves a `tmp_dcm2bids` subdirectory with a bunch of correctly converted but not BIDS-compliant, renamed .nii.gz files corresponding to acquisitions (e.g. revphase, phase1/phase2) that are not in `sequences.txt`. However, thanks to the `.gitignore` file, this directory is not added to git nor git-annex! Hence, these can be deleted without requiring a `datalad save`, but you may want to keep the log:

```bash
cd /data/proj_discoverie/BIDS/tmp_dcm2bids
rm -r sub-INF003
```

### 5. Check your converted .nii.gz files using fsleyes

- Log any abnormalities in your `trouble_in_paradise.xlsx` file in your superdataset directory!
- If you notice **abnormalities that were not present when checking your DICOMs** for the same subject, something went wrong with conversion — you may want to try again, or use another conversion method.
- If you decide to **exclude an entire subject** at this stage (unlikely — typically you will exclude because of fatally bad DICOMs, or after QC and preprocessing):
  - do not proceed with the next steps for this subject;
  - create a new subdirectory `BIDS/off_study`;
  - move (not copy) your entire subject directory there;
  - save the change to your datalad sub- and superdataset — see [instructions](http://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#moving-files-from-or-into-subdirectories) about moving files/directories.
- If you decide to **exclude (a) certain run(s)** at this stage (also unlikely):
  - do proceed with the next steps for this subject;
  - that run will be moved to a subject-specific `off_study` directory after QC, preprocessing, and creation of events.tsv files (see below).

## Set up QC and preprocessing pipeline

**NOTE:** we largely follow the procedures in [this usecase](http://handbook.datalad.org/en/latest/beyond_basics/101-171-enki.html) of the Datalad handbook, which crosslinks to [this](http://handbook.datalad.org/en/latest/basics/101-133-containersrun.html) and [this](http://handbook.datalad.org/en/latest/usecases/reproducible_neuroimaging_analysis.html#usecase-reproduce-neuroimg) relevant section.

### Create the pipeline subdataset

```bash
datalad create --description "pipeline subdataset for mriqc and fmriprep containers for discoverie project" -d . -c text2git pipeline
```

#### Make the git (annex) repo writable by our user group

```bash
cd pipeline
git config core.sharedrepository world
cd .git
chmod -R g+rwX ./*
```

### Add the mriqc container to the pipeline subdataset

**NOTE:** the container with the latest stable mriqc version is available on the [Datalad Repository](http://datasets.datalad.org/?dir=/repronim/containers/images/bids), and we use the [`datalad containers-add`](http://docs.datalad.org/projects/container/en/latest/generated/man/datalad-containers-add.html) command to add it to our subdataset. Hence, change the URL below to the latest stable version!

```bash
cd /data/proj_discoverie/pipeline
datalad containers-add mriqc --url https://datasets.datalad.org/repronim/containers/images/bids/bids-mriqc--24.0.2.sing --call-fmt 'singularity run --cleanenv -B "$PWD,/data/singularity/:/data/singularity/" {img} {cmd}'
```

### Copy the freesurfer license file into the pipeline subdataset

```bash
cp /opt/KUL_apps/freesurfer/license.txt .
datalad save --to-git -m "add freesurfer license-file" license.txt
```

### Add the fmriprep container to the pipeline subdataset

**NOTE:** the container with the latest stable fmriprep version is available on the [Datalad Repository](http://datasets.datalad.org/), and we use the [`datalad containers-add`](http://docs.datalad.org/projects/container/en/latest/generated/man/datalad-containers-add.html) command to add it to our subdataset. However, do not upgrade fmriprep beyond version 24 in the link below, because more recent versions (25 and above) have issues with the fieldmap-less distortion correction we are using!

```bash
datalad containers-add fmriprep --url https://datasets.datalad.org/repronim/containers/images/bids/bids-fmriprep--24.0.1.sing --call-fmt 'singularity run --cleanenv -B "$PWD,/data/singularity/:/data/singularity/" {img} {cmd} --fs-license-file "$PWD/{img_dspath}/license.txt"'
```

### Add the chp-seg container to the pipeline subdataset (optional)

**Only needed if you want to segment the choroid plexus from T1w images** in your dataset, with [chp_seg](https://github.com/Center-of-Imaging-Biomarker-Development/chp_seg). Skip this step otherwise.

**NOTE:** unlike mriqc and fmriprep, chp-seg is not a BIDS app and is only distributed as a Docker image. Hence, we first convert it into a singularity image, and it needs its own `call-fmt` rather than our standard one. Why each part of that `call-fmt` is needed, a troubleshooting table, and a general recipe for adding any other Docker-only tool are in [this detailed guide](pipeline/LaBGAS_docker_to_datalad_container.md).

**NOTE:** only Lukas and Melina can run the `singularity build` command on our server, so ask one of them to build the image for you.

```bash
cd /data/proj_<study>/pipeline
singularity build chp_seg_1.0.2.sif docker://kilianhett/chp_seg:1.0.2
datalad containers-add chp-seg -i chp_seg_1.0.2.sif \
  --call-fmt 'mkdir -p "{{outputs[0]}}" && singularity exec --cleanenv --env PATH=/opt/ANTs/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin --pwd /app -B "$PWD/{{inputs[0]}}:/data/in,$PWD/{{outputs[0]}}:/data/out,$PWD/BIDS/.git:/.git,/data/singularity/:/data/singularity/" {img} /usr/bin/python3 ./serialize_process {cmd}'
datalad save -m "add chp-seg 1.0.2 container to pipeline"
cd /data/proj_<study>
datalad save -m "add chp-seg 1.0.2 container to pipeline"
```

**NOTE:** always pin the version (`:1.0.2`) and put it in the file name; never use `:latest`. The image is ~7.6 GB, so the build takes a while.

**IMPORTANT NOTE:** `containers-add` does not save the image itself, so run `datalad save` twice, in the pipeline subdataset and in the superdataset; otherwise `containers-run` refuses to run with `run(impossible): ... clean dataset required`.

## Quality control

### 1. Create the mriqc subdataset

Go back to your superdataset folder:

```bash
datalad create --description "mriqc subdataset for discoverie project" -c text2git -d . mriqc
```

#### Adapt the subdataset configuration

```bash
cd /data/proj_discoverie/mriqc
nano .gitattributes
```

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
```

Add this line:

```
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save, enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

### 2. Run mriqc wrapped in a datalad containers-run command

**NOTE:** contrary to the mriqc documentation, we use [singularity containers to run](https://www.nipreps.org/apps/singularity/) mriqc rather than docker containers, since running with docker leads to permission issues.

See the [`datalad containers-run` docs](http://docs.datalad.org/projects/container/en/latest/generated/man/datalad-containers-run.html).

```bash
cd /data/proj_discoverie
datalad containers-run -m "run mriqc on sub-KUL001" -i "BIDS/sub-KUL001/*" -o "mriqc/sub-KUL001/*" -n pipeline/mriqc BIDS mriqc participant --participant-label KUL001 --verbose --verbose-reports --fd_thres 0.9 --n_cpus 24 --mem-gb 128
```

**NOTE:** in addition to correctly putting the output in the mriqc directory, this command currently creates a `work` directory with lots of temporary junk under the root of the superdataset, but thanks to the `.gitignore` file in the superdataset, this directory is not added to git-annex and can simply be deleted without needing a `datalad save` afterwards:

```bash
rm -r work
```

### 3. Check the html output of mriqc

- Log any abnormalities in your `trouble_in_paradise.xlsx` file in the root of your project directory! Some examples of head motion artifacts can be found on the last page of the MR8 scan protocol.
- **Do NOT exclude subjects based on mriqc alone** — always run fmriprep and decide afterwards!

## Preprocessing

**NOTE:** we largely follow the procedures in [this usecase](http://handbook.datalad.org/en/latest/beyond_basics/101-171-enki.html) of the Datalad handbook, which crosslinks to [this](http://handbook.datalad.org/en/latest/basics/101-133-containersrun.html) and [this](http://handbook.datalad.org/en/latest/usecases/reproducible_neuroimaging_analysis.html#usecase-reproduce-neuroimg) relevant section.

### 1. Create the derivatives subdataset

```bash
datalad create --description "derivatives subdataset for moodbugs wp3 project" -c text2git -d . derivatives
```

#### Adapt the subdataset configuration

```bash
cd /data/proj_moodbugs/proj_moodbugs_wp4/derivatives
nano .gitattributes
```

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
```

Add this line:

```
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save, enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

Make sure you are in the correct `derivatives` folder:

```bash
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

### 2. Run fmriprep wrapped in a datalad containers-run command

**NOTE:** contrary to the fmriprep documentation, we use [singularity containers to run fmriprep](https://www.nipreps.org/apps/singularity/) rather than docker containers, since running with docker leads to permission issues (see this [Neurostars thread](https://neurostars.org/t/problem-wrapping-bash-commands-in-datalad-run/20232/23))!

```bash
cd /data/proj_discoverie
datalad containers-run -m "run fmriprep on sub-KUL001" -i "BIDS/sub-KUL001/*" -o "derivatives/fmriprep/sub-KUL001/*" -n pipeline/fmriprep BIDS derivatives participant --participant-label KUL001 --fs-no-reconall --fd-spike-threshold 0.9 --dvars-spike-threshold 2 --verbose --output-spaces MNI152NLin2009cAsym:res-2 --ignore fieldmaps --use-syn-sdc --n-cpus 24 --mem-mb 128000
```

**NOTE:** we use the [fieldmap-less susceptibility distortion correction method](https://fmriprep.org/en/0.8.0/api/index.html#sdc-fieldmapless).

**NOTE:** in addition to correctly putting the output in the `derivatives/fmriprep` directory, this command currently creates a `work` directory with lots of temporary junk under the root of the subdataset, but thanks to the `.gitignore` file in the superdataset, this directory is not added to git-annex and can simply be deleted without needing a `datalad save` afterwards:

```bash
rm -r work
```

### 3. Check the html output of fmriprep

- Log any abnormalities in your `trouble_in_paradise.xlsx` file in the root of your project directory! Some examples of head motion artifacts can be found on the last page of the MR8 scan protocol.
- If you decide to **exclude the entire subject** at this stage (based on a priori criteria noted in the respective sheet of your `trouble_in_paradise.xlsx` file):
  - *derivatives subdataset*: create a new subdirectory `derivatives/fmriprep/off_study`, and move (not copy) your entire subject directory there;
  - *BIDS and sourcedata subdatasets*: move your entire subject directory into newly created `BIDS/off_study` and `sourcedata/off_study` directories, to keep the list of subjects in sourcedata, BIDS, and derivatives subdatasets consistent;
  - save the changes to your datalad sub- and superdatasets — see [instructions](http://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#moving-files-from-or-into-subdirectories) about moving files/directories.
- If you decide to **exclude (a) certain run(s)** at this stage (based on a priori criteria noted in the respective sheet of your `trouble_in_paradise.xlsx` file):
  - *derivatives subdataset*: create a new subject-specific subdirectory `derivatives/fmriprep/sub-xxx/func/off_study`, and move (not copy) all files corresponding to the excluded run there;
  - *BIDS subdataset*: create a new subject-specific subdirectory `BIDS/sub-xxx/func/off_study`, and move (not copy) all files corresponding to the excluded run there;
  - *sourcedata subdataset*: create a new subject-specific subdirectory **within the logfiles subdirectory**, `sourcedata/sub-xxx/logfiles/off_study`, and move (not copy) the log files corresponding to the excluded run(s) there — do NOT move nor delete DICOMs!
  - save the changes to your datalad sub- and superdatasets — see [instructions](http://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#moving-files-from-or-into-subdirectories) about moving files/directories.

**NOTE — run `git annex fix` after the move, but only if the files were already saved.** This
is the common case at this stage: you have run `datalad save`, so the images are annexed and
appear in the working tree as **symlinks whose target is a RELATIVE path** into
`.git/annex/objects`. Moving a file one directory deeper (which every move above does) leaves
that target pointing one level too high, and the symlink breaks — silently, because `git mv`
reports success and `git status` shows a clean rename. Repair it from the subdataset root
before saving:

```bash
git annex fix <the moved path>      # e.g. git annex fix sub-0190 sub-0383
```

Measured on `proj_cfs` while moving two subjects into `off_study`: immediately after `git mv`,
**15 of the 30 files in `BIDS` were broken symlinks**; `git annex fix` rewrote all of them and
left 0 broken. Exactly the annexed files broke — the `.json` sidecars, which `.gitattributes`
keeps in git proper rather than the annex, are real files and were unaffected.

**When you do NOT need it:**

- **the data are not saved yet** — freshly converted images that are still untracked are real
  files, so a plain `mv` is all that is needed. This is often the situation if you exclude a
  subject or run right after conversion and QC, before the first `datalad save`;
- **the annexed files are unlocked** (`git annex unlock`, or a v7 adjusted branch) — those are
  also real files in the working tree, not symlinks, so nothing relative can break.

So the rule of thumb is: **if `ls -l` shows an `l` and a `../../..` target, you need
`git annex fix` after moving it.** Check with `find <path> -xtype l` — it lists exactly the
broken symlinks, and should return nothing once you are done.

## Choroid plexus segmentation with chp-seg (optional)

**Only needed if you want to segment the choroid plexus from T1w images**, and only after you have added the chp-seg container to your pipeline subdataset (see [above](#add-the-chp-seg-container-to-the-pipeline-subdataset-optional)). chp-seg only needs the T1w images in your BIDS subdataset, not the fmriprep output. It runs on CPU only and needs at least 6 GB RAM.

Always run it from the root of your superdataset:

```bash
cd /data/proj_<study>
datalad containers-run -n pipeline/chp-seg -m "chp-seg on sub-XXX ses-01" -i BIDS/sub-XXX/ses-01/anat -o derivatives/chp-seg "--sequence_type T1 --name_pattern T1w.nii"
```

**NOTE:** `-i` must be the **folder that contains the images** (the `anat` folder), not the image itself.

**NOTE:** use `--name_pattern T1w.nii` and not just `T1w`, otherwise the `.json` sidecar and other files with `T1w` in their name also match.

**NOTE:** on the very first run you will see `status(error): derivatives/chp-seg [File unknown to git]` before the command starts. This is harmless.

The output, in `derivatives/chp-seg/<sub_ses_image name>/`, is the N4 bias-corrected T1w image in native space, the choroid plexus mask (`*_chp_mask.nii.gz`), and a pdf QA report. Check the QA report of every subject.

To run all subjects and sessions in one go, use the loop in [section 4b of the detailed guide](pipeline/LaBGAS_docker_to_datalad_container.md#4b-all-subjects-and-sessions); it skips subjects that are already done and logs failures.

**IMPORTANT NOTE:** if a run fails, datalad does not save anything. Remove the partial output (`rm -rf derivatives/chp-seg/sub-XXX_ses-01_T1w`) before you try again.

## Creating events.tsv files (and a phenotype file)

**Before choosing between the three cases below, check your logfiles.** A task can
have a fixed *condition order* while its *onsets* still vary per subject — self-paced
ratings, a jittered ITI, or a run that starts on a subject-dependent trigger all
do this. In `proj_bitter-reward`, the food-images block task has an identical
`trial_type` column for every subject but a **unique onset vector for all 21 of
them**, so a single study-level file would have been wrong. Compare the `onset`
column across a few subjects, not the `trial_type` column.

`firstlevel` resolves whichever of the three cases below applies, via
[`LaBGAScore_firstlevel_find_events`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/functions/LaBGAScore_firstlevel_find_events.m):
it looks for a run-specific file first, then walks up through `ses/func`, `ses`,
`sub/func`, `sub` to the dataset root, and logs which level it resolved. You
therefore do not need to duplicate a study-level file per subject.

### Case #1: study-specific events.tsv files

For some tasks (like the MIST used in proj_discoverie), the onsets and durations of (blocks of) stimuli are the same for every run and every subject. In this case, it suffices to manually create one `task-MIST_events.tsv` file for the entire study and copy it to the root of your BIDS subdataset (as noted above, `KUL_dcm2bids.sh` will put it there for you if you include it in your `study_config` directory in your superdataset) — all subjects and runs will inherit it due to [BIDS' inheritance principle](https://bids-specification.readthedocs.io/en/stable/02-common-principles.html#the-inheritance-principle).

### Case #2: subject-specific events.tsv files

There may be cases where onsets and durations of (blocks of) stimuli are the same for every run in a subject, but not across subjects, although this case is expected to be rare and has not yet been encountered, so the optimal approach has not been tested. The "manual" approach above may work, as well as a more automated/scripted approach below. In any case, your subject-specific file should be named `sub-KUL001_task-MIST_events.tsv` and placed under `BIDS/sub-KUL001/func` for each subject.

### Case #3: run-specific events.tsv files

For most tasks (like the sweettaste task used in proj_erythritol_4a), the onsets and/or durations are randomized in each run in each subject. In this case, creating the run-specific `sub-KUL001_task-sweettaste_run-x_events.tsv` files manually would be very tedious and error-prone, so you need to write a (Matlab) script that generates these automatically from the logfiles generated by Presentation or other software used during scanning to present stimuli and log responses. This script will hence be highly study-specific, but there is an example in the [LaBGAScore GitHub repo](https://github.com/labgas/LaBGAScore) which you can download, rename, and adapt to your study. This example script also includes an option (turned on by default) to create a single phenotype file (e.g. `ratings.tsv`). For designs with more than one session and/or more than one task per session, use [`LaBGAScore_prep_s1_write_events_tsv_multisess_multitask.m`](https://github.com/labgas/LaBGAScore/blob/main/prep/LaBGAScore_prep_s1_write_events_tsv_multisess_multitask.m) instead, which writes `sub-*_ses-*_task-*_run-*_events.tsv` and is the counterpart of the `s1a`/`s2a` first-level scripts.

#### 1. Download the example script from the LaBGAScore GitHub repo and rename it

**NOTE:** you need the raw file URL — see [this Neurostars thread](https://neurostars.org/t/datalad-download-url-failing-to-download-scripts-from-github-correctly/20353).

```bash
cd /data/proj_erythritol/proj_erythritol_4a/code
datalad download-url -m "downloading example script to create events.tsv files from LaBGAScore Github repo" -d . --path=prep/ery_4a_prep_s1_write_events_tsv.m https://raw.githubusercontent.com/labgas/LaBGAScore/main/prep/LaBGAScore_prep_s1_write_events_tsv.m
```

Since this script calls the [`LaBGAScore_prep_s0_define_directories`](https://github.com/labgas/LaBGAScore/blob/main/prep/LaBGAScore_prep_s0_define_directories.m) LaBGAScore script under the hood, we want to add that script to our code subdataset in the same way:

```bash
datalad download-url -m "downloading helper script defining directories from LaBGAScore Github repo" -d . --path=prep/ery_4a_prep_s0_define_directories.m https://raw.githubusercontent.com/labgas/LaBGAScore/main/prep/LaBGAScore_prep_s0_define_directories.m
```

Save these modifications of the subdataset to your superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "downloaded example script to create events.tsv files, and helper script, from LaBGAScore Github repo"
```

#### 2. Add the code subdataset to your Matlab path

```bash
matlab &
```

Execute the following commands in the Matlab terminal:

```matlab
addpath(genpath('/data/proj_erythritol/proj_erythritol_4a/code'),'-end');
savepath;
```

#### 3. Adapt the script to your study

**NOTE:** to test/debug your script, it is recommended to make a copy of the sourcedata, BIDS, and derivatives directories for one (or a few, if you want to test the option to loop over subjects) subject(s) before running it on your datalad dataset. Make sure this copy is not inside your superdataset. Use the `--dereference` flag in your [`cp` command](http://manpages.ubuntu.com/manpages/trusty/man1/cp.1.html) to avoid copying the symlinks to git-annex outside of the datalad dataset!

#### 4. Run the script

Run it from the Matlab command line, with the root directory of your superdataset as the working directory:

```matlab
ery_4a_prep_s1_write_events_tsv
```

Then save the `events.tsv` files (and `phenotype.tsv`, if you chose that option) it wrote to the BIDS subdataset and the superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "ran ery_4a_prep_s1_write_events_tsv.m on all subjects"
```

#### 5. Check the events.tsv files (and phenotype.tsv file if that option is chosen) generated by the script!

Go back to debugging/testing if you encounter errors! There are some sanity checks built into the example script above, which you should keep for your script, but no errors or warnings does not automatically imply that the onsets and durations in your output files are correct!

## Smoothing

Use the [`LaBGAScore_prep_s2_smooth.m`](https://github.com/labgas/LaBGAScore/blob/main/prep/LaBGAScore_prep_s2_smooth.m) script, which creates, saves, and runs SPM smoothing batches. For datasets with more than one session, use [`LaBGAScore_prep_s2_smooth_multisess.m`](https://github.com/labgas/LaBGAScore/blob/main/prep/LaBGAScore_prep_s2_smooth_multisess.m) instead, which loops over `ses-<n>` subdirectories and takes an extra `nr_sess` option.

### 1. Download the script from the LaBGAScore GitHub repo and rename it

**NOTE:** you need the raw file URL — see [this Neurostars thread](https://neurostars.org/t/datalad-download-url-failing-to-download-scripts-from-github-correctly/20353).

```bash
cd /data/proj_erythritol/proj_erythritol_4a/code
datalad download-url -m "downloading smoothing script from LaBGAScore Github repo" -d . --path=prep/ery_4a_prep_s2_smooth.m https://raw.githubusercontent.com/labgas/LaBGAScore/main/prep/LaBGAScore_prep_s2_smooth.m
```

Save this modification of the subdataset to your superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "code subdataset: downloaded smoothing script from Github"
```

### 2. Check the script and change options if needed

```bash
cd /data/proj_erythritol/proj_erythritol_4a/code/prep
matlab &
```

```matlab
edit ery_4a_prep_s2_smooth.m
```

**NOTE #1:** the options for smoothing defined in the first section of the script (fwhm for kernel, prefix for smoothed images) can be considered LaBGAS defaults, but there may be study-specific reasons to change them! If you change `prefix`, change `DSGN.funcnames` in your first-level `s1` script to match — every shipped example globs for `s6*`, and a mismatch means first level finds no images. Note also that `prefix` and `fwhm` are independent: the prefix is a label, not something derived from the kernel, so keeping them consistent is up to you.

**NOTE #2:** the `subjs2smooth` option is turned off by default, which causes the script to loop over all subjects in your `derivatives/fmriprep` directory. We recommend smoothing all of your subjects in one go at the end of data collection (contrary to all the steps above, which you should do ASAP after scanning a subject) — in that case, you can keep the default options in the core script. However, if you want to smooth only one or a few subjects, you can specify them as a cell array in the `subjs2smooth` variable at the beginning of the script. In that case, you may not always want to `datalad save` the minor changes to the script, so you may discard the changes in your workspace (but be careful with this destructive git command — do not use it if you don't understand what it is doing!):

```bash
git reset --hard
```

### 3. Run the script

Run it from the Matlab command line, with the root directory of your superdataset as the working directory:

```matlab
ery_4a_prep_s2_smooth
```

Then save the smoothed images it wrote to the derivatives subdataset and the superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "ran ery_4a_prep_s2_smooth.m on all subjects"
```

## Clean up sourcedata to save space (optional)

From this stage onwards, or later, we can save a considerable amount of space by cleaning up the sourcedata subdataset, **provided its structure matches exactly the structure of the sourcedata folder on the J-drive**.

**NOTE:** only do this if you know what you are doing — RTFM and/or talk to Lukas!

There is now a [LaBGAScore Matlab function](https://github.com/labgas/LaBGAScore/blob/main/clean/LaBGAScore_move_repos_matlabpath.m) to do this automatically, but again, know what you are doing!

There are two possible scenarios.

### DICOM files are stored in git-annex

This is the case if `**/DICOM` is not added to your `.gitignore` file in your sourcedata subdataset (see [above](#create-a-gitignore-file-in-sourcedata)).

In this case, we use the very useful [`datalad drop`](https://docs.datalad.org/en/stable/generated/man/datalad-drop.html) command, rather than simply using Linux' [`rm`](https://manpages.ubuntu.com/manpages/bionic/man1/rm.1.html) command. This removes the files irreversibly from the local subdataset, but keeps the symlinks in git (with the purpose of being able to get them back using [`datalad get`](https://docs.datalad.org/en/stable/generated/man/datalad-get.html) if a remote copy is available, for example on GIN — see below), but this is not the case here since we never publish the sourcedata subdataset, as it contains patient info. However, we have a copy of the sourcedata on the J-drive, so dropping the files here is safe.

**NOTE:** if your files are stored in git-annex, this is the only way to save space, since using `rm` will remove the files and their symlinks, but keep them in git-annex's history, from which they can be retrieved by moving back in time — they keep on using space there! This is clearly explained [here](https://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#removing-a-file-but-keeping-content-in-history) in the Datalad handbook.

```bash
cd /data/superdataset/sourcedata
datalad drop --reckless availability
```

Note that the `--reckless` flag is needed to override the default safety setting, which only allows dropping if at least one verified remote copy exists — not the case here, as explained above.

### DICOM files are gitignored

In case `**/DICOM` is added to your `.gitignore` file in your sourcedata subdataset, the files cannot be dropped, only removed using `rm` followed by `datalad save`, which will however save space since the files were never stored in git-annex and hence do not stay there nor take up space.

**NOTE:** do NOT remove the folder structure with one folder per subject (needed for sanity checks in subsequent scripts) — remove content in each subject folder instead (the abovementioned script does this); below is the manual way:

```bash
cd /data/superdataset/sourcedata/sub-001
rm -r *
```

Repeat for every subject folder, and `datalad save` at the end.

## First-level analysis

First-level analysis can be run flexibly using the three scripts in the [`firstlevel` directory of the LaBGAScore Github repo](https://github.com/labgas/LaBGAScore/tree/main/firstlevel), plus `s1a`/`s2a` as the multisession/multitask variant. A separate phMRI (pharmacological challenge) chain (`s1b`/`s2b`/`s3b`/`s3c`) exists for continuous designs in which a substance is administered mid-scan.

The scripts themselves are extensively annotated and documented, and that documentation is consolidated in two reference guides in the same folder: [`firstlevel/README.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README.md) for the task-fMRI chain (the `LaBGAS_options` reference, the `DSGN` structure and the CANlab documentation for it, the noise model, parametric modulators, single-trial models, what lands on disk, and the contrast-order contract with the second-level scripts) and [`firstlevel/README_phMRI.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README_phMRI.md) for the phMRI chain. The procedure below — creating the subdataset, downloading and renaming the scripts, and running them — is not repeated there.

Another great resource on first-level analysis using CANlab tools is Michael Sun's Matlab live script walkthrough, which can be found [here](https://drive.google.com/drive/folders/1-M5UvibmsWXVCIrR31-qJNu506pDA_0t).

### 1. Create the first level subdataset

```bash
datalad create --description "firstlevel subdataset for erythritol_4a project" -c text2git -d . firstlevel
```

#### Adapt the subdataset configuration

**NOTE:** this may need to be slightly adapted after thoroughly checking which types of files are annexed and which are not with the default configuration.

```bash
cd /data/proj_erythritol/proj_erythritol_4a/firstlevel
nano .gitattributes
```

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
```

Add this line:

```
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save, enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

```bash
cd /data/proj_erythritol/proj_erythritol_4a/firstlevel
git config core.sharedrepository world
cd .git
chmod -R a+rwX ./*
```

#### Create a .gitignore file

This is done to keep certain files/directories completely out of git or git-annex, such as temp, work, or log directories, to prevent them from clogging the repos and keep the dataset lightweight!

```bash
cd /data/proj_erythritol/proj_erythritol_4a/firstlevel
nano .gitignore
```

```
**/canlab_glm_logs/*
```

`Ctrl+O` to save the file, followed by enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "created .gitignore file"
```

### 2. Create a model-specific subdirectory

**IMPORTANT NOTE:** even if you do not anticipate running several first-level models, always create a model-specific directory to keep things consistent and organized, e.g.:

```bash
cd /data/proj_erythritol/proj_erythritol_4a/firstlevel
mkdir model_1_conds_pmods
```

### 3. Download the scripts from the LaBGAScore GitHub repo to your code subdataset and rename them

We want to include all our code in the code subdataset of our datalad superdataset, also the generic scripts, so we consistently download and rename them, like we did with the earlier prep scripts.

> **Download from the repo, never copy from another study.** It is tempting to
> copy a previous study's renamed scripts and search-replace the prefix, since
> they already carry the study-specific settings. Don't: those copies were frozen
> when they were made and have drifted. Measured on 2026-10-01, one study's
> second-level copies were 66, 144, 460 and 628 lines behind the current
> templates - and the 460 and 628 are `core_scripts_to_run_without_modifying`, so
> more than half of each current script was missing, along with two fixes already
> made upstream. Download fresh, then port only the genuinely study-specific
> values from the old copy, checking the template's own history
> (`git log -L '/^<option> /,+1:<file>'`) to tell a real study choice from a
> former default that has since moved on.

**IMPORTANT NOTE:** always create a model-specific directory (with the same name as the corresponding model-specific directory in your firstlevel — and later secondlevel — subdatasets), and include a model index (`m1`, etc.) in your script name, even if you do not anticipate running several first-level models, to keep things consistent and organized.

Example for the first script:

```bash
cd /data/proj_erythritol/proj_erythritol_4a/code
mkdir firstlevel
mkdir model_1_conds_pmods
```

Run the following from the code directory, NOT the subdirectories:

```bash
datalad download-url -m "downloading first level design script from LaBGAScore Github repo" -d . --path=firstlevel/model_1_conds_pmods/ery_4a_firstlevel_m1_s1_options_dsgn_struct.m https://raw.githubusercontent.com/labgas/LaBGAScore/main/firstlevel/LaBGAScore_firstlevel_s1_options_dsgn_struct.m
```

Save this modification of the subdataset to your superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "code subdataset: downloaded first level design script from Github"
```

### 4. Check the script(s) and make study-specific adaptations where needed

The scripts themselves are extensively annotated and documented, hence we refer to their documentation — and to [`firstlevel/README.md`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/README.md), which consolidates it — here. The table below gives a short description of each of the three core scripts, based on the *USAGE* section of their Matlab header documentation.

| # | Script | Description |
|---|---|---|
| 1 | [`LaBGAScore_firstlevel_s1_options_dsgn_struct`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/LaBGAScore_firstlevel_s1_options_dsgn_struct.m) | Sets the options and creates a CANlab-style DSGN structure variable, which is used by `LaBGAScore_firstlevel_s2_fit_model.m` to fit the first-level models using CANlab and SPM functions. Should be run from the root directory of your superdataset. Highly study-specific, since conditions, contrasts, and other design choices differ across studies — the version in the repo is a worked example from the `proj_erythritol_4a` study, and needs to be downloaded and adapted to your own code subdataset. **NOTE:** Michael Sun's [`promptDSGN.m`](https://github.com/canlab/CanlabCore/blob/master/CanlabCore/GLM_Batch_tools/promptDSGN.m) script can help you build your DSGN structure! |
| 2 | [`LaBGAScore_firstlevel_s2_fit_model`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/LaBGAScore_firstlevel_s2_fit_model.m) | Fits the first-level model in 8 steps: (1) checks out and adds the necessary CANlab Github repos to your Matlab path; (2) creates the first-level directory structure (**NOTE:** if using datalad, create the firstlevel directory without subdirectories first via datalad commands); (3) reorganizes your derivatives directories and their content per subject into run-specific subdirectories; (4) extracts/creates noise regressors from the fMRIprep output or CANlab functions (by default the global CSF signal, 12 head motion parameters, or 24 with `movement_reg_quadratic = true`, and dummy spike regressors) and saves them to the run-specific directories; (5) extracts onsets, durations, and parametric modulators from the `events.tsv` files created by `LaBGAScore_prep_s1_write_events_tsv.m` and saves them to the run-specific directories; (6) plots the design (matrix) of conditions and parametric modulators per run and saves the plots to a model-specific subdirectory; (7) defines and estimates the first-level model and saves the SPM batches; (8) runs diagnostics and publishes an html report by calling `LaBGAScore_firstlevel_s3_diagnose_model.m`. `LaBGAScore_firstlevel_s1_options_dsgn_struct.m` should always be run first — this script checks whether that has been done, and runs it if not. Generic script, tested on Ubuntu 20.04.3 and Windows 10; should not need study-specific modification beyond renaming the generic script names to your study-specific ones at the line numbers indicated in the script. |
| 3 | [`LaBGAScore_firstlevel_s3_diagnose_model`](https://github.com/labgas/LaBGAScore/blob/main/firstlevel/LaBGAScore_firstlevel_s3_diagnose_model.m) | Runs diagnostics on the first-level model and publishes an html report using CANlab's `scn_spm_design_check` function, and saves the variance inflation factors as a `.mat` file. Should be called from `LaBGAScore_firstlevel_s2_fit_model.m` — not intended for standalone use. |

### 5. Run the script

You only need to run the second script, since it calls the first and third under the hood. Run it with the **root directory of your superdataset** as the working directory — `prep_s0_define_directories` derives every path from `pwd`, so running from elsewhere silently points the analysis at the wrong tree.

From the Matlab command line:

```matlab
ery_4a_firstlevel_m1_s2_fit_model
```

Or headless from the Linux command line, which is the default for second level and works equally well here — first-level fits take hours, and this survives logout ([step 2a](#2a-running-headless)):

```bash
setsid nohup /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_erythritol/proj_erythritol_4a \
    -s ery_4a_firstlevel_m1_s1_options_dsgn_struct \
    ery_4a_firstlevel_m1_s2_fit_model \
    > firstlevel.log 2>&1 < /dev/null &
```

Then save the output it wrote to the derivatives and firstlevel subdatasets and the superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "ran ery_4a_firstlevel_m1_s2_fit_model.m on all subjects"
```

#### Memory, and running subjects in parallel

SPM estimates a model in chunks of at most `defaults.stats.maxmem` bytes of data, and a MATLAB process peaks at several times that chunk: SPM holds raw, whitened/filtered and residual copies of it at once. The chunk size changes memory use and speed, **not the estimates**.

The server's shared SPM (`/opt/KUL_apps/spm12/spm_defaults.m`) sets `maxmem = 2^32` (4 GB) since 2026-10-30. It used to be `2^36.7` (~112 GB), which processed a whole subject in a single chunk. On 2026-10-30 four parallel phMRI fits (3 sessions × 1416 volumes) exhausted the server's 251 GB of RAM. The kernel's OOM killer then killed fits, and the server's monitoring agents with them. Measured on one such subject (34 GiB of data as double):

| `maxmem` | chunks | peak RAM per MATLAB process | estimation time |
|---|---|---|---|
| `2^36.7` (old) | 1 | ~138 GB (killed) | 20.6 min alone, 31.9 min with 3 other fits |
| `2^34` | 3 | 62–67 GB | 21–23 min |
| `2^32` (current) | 9 | **17 GB** | 25 min |

Because of the lab's `mask.thresh = -Inf` (see below), SPM processes every voxel of the bounding box. A subject's data size is therefore roughly *number of scans × 1.08 M voxels × 8 bytes* at 2 mm MNI resolution.

- **This server is shared.** Count other users' jobs before starting several fits, and check `free -g`.
- **To run subjects in parallel, use one MATLAB process per subject**, so a crash or kill loses one subject. A killed subject leaves a specification-only `SPM.mat`. Refitting into that directory makes SPM ask "stop|continue", which a headless run cannot answer, so remove the directory first.
- **To use a different value for one job**, put an `spm_my_defaults.m` on that job's path instead of editing the shared file:

  ```matlab
  global defaults                 % required: without it the setting is silently ignored
  defaults.stats.maxmem = 2^33;
  ```

  SPM then prints *"Modified fields: stats"* when it loads its defaults. The chunk count in the log (`Chunk 1/9`) confirms what was used.

#### The lab's edits to the shared SPM defaults

`/opt/KUL_apps/spm12/spm_defaults.m` (SPM12 r7771) differs from the SPM release in five settings, each marked `% lukasvo76 edited` in the file. The file is not under version control, so keep a dated backup next to it before you change it (e.g. `spm_defaults.m.orig_20261030`).

| setting | lab value | SPM default | why |
|---|---|---|---|
| `stats.fmri.hpf` | 180 | 128 | CANlab default |
| `stats.fmri.cvi` | `'none'` | `'AR(1)'` | CANlab default; scripts that want AR(1) (e.g. the phMRI chain) set it explicitly in their batch |
| `mask.thresh` | `-Inf` | 0.8 | CANlab default: no implicit masking |
| `stats.topoFDR` | 0 | 1 | CANlab default |
| `stats.maxmem` | `2^32` | `2^29` | see above |

These apply to every SPM batch on the server that does not set the field itself. Copies of `spm_defaults.m` also exist in `cocoanCORE` and `CanlabPrivate`. SPM's own copy wins only while `/opt/KUL_apps/spm12` comes first on the path, so put SPM first (`-P` for the headless wrapper).

### 6. Check the first-level results

You can obviously check your results using the SPM GUI, but the scripts also produce output which you can use for quality control and scanning the results:

#### Run-specific plots of the design (matrix)

Saved as individual .png image files in `derivdir/fmriprep/sub-xxx/func/run-x/model_x`.

#### Subject-specific reports of design, collinearity, and results per contrast

Saved as an html report and individual .png image files in `firstlevel/model_x/sub-xxx/diagnostics`.

Further quality control will be done at the group level in the early stage of second-level analysis (see below).

## Second-level analysis

Second-level analysis can be run flexibly using the scripts in the [LaBGAS fork of the CANlab_help_examples Github repo](https://github.com/labgas/CANlab_help_examples/tree/master/Second_level_analysis_template_scripts).

**NOTE:** the most important scripts may move/get copied to LaBGAScore in the future, but not for now, as this would imply losing the ability to merge the LaBGAS fork of this repo with the original CANlab fork, which is ultimately the aim.

The scripts themselves are annotated and documented, hence we refer to their documentation here, but also provide an overview of the typical order in which to execute them [below](#4-check-the-scripts-and-make-study-specific-adaptations-where-needed-1). See also the [CANlab documentation](https://canlab.github.io/batch/) about these second-level batch scripts.

### 1. Create the second level subdataset

```bash
datalad create --description "secondlevel subdataset for erythritol_4a project" -c text2git -d . secondlevel
```

#### Adapt the subdataset configuration

**NOTE:** this may need to be slightly adapted after thoroughly checking which types of files are annexed and which are not with the default configuration.

```bash
cd /data/proj_erythritol/proj_erythritol_4a/secondlevel
nano .gitattributes
```

```
* annex.backend=MD5E
**/.git* annex.largefiles=nothing
```

Add this line:

```
** annex.largefiles=(largerthan=100kb)
```

Change this line:

```
* annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

into:

```
** annex.largefiles=((mimeencoding=binary)and(largerthan=0))
```

`Ctrl+O` to save + enter, `Ctrl+X` to exit nano.

Save this change to the subdataset (and again to the superdataset afterwards):

```bash
datalad save -m "adapted rules for annexing in .gitattributes"
```

#### Make the git (annex) repo writable by our user group

```bash
git config core.sharedrepository world
cd .git
chmod -R g+rwX ./*
```

### 2. Create a model-specific subdirectory corresponding to its firstlevel sibling

**IMPORTANT NOTE:** even if you do not anticipate running several first-level models, always create a model-specific directory to keep things organized and consistent with your firstlevel subdataset.

#### Naming convention

A second-level model is named after the **first-level model it is built on**, so the name says where its data came from:

```
model_<firstlevel number><letter>_<description>
```

- **`<firstlevel number>`** — the number of the first-level model supplying the con images, i.e. the `model_<N>_*` directory in `firstlevel/`. Everything derived from `firstlevel/model_2_basic` starts `model_2`.
- **`<letter>`** — distinguishes second-level analyses derived from that same first-level model: `a`, `b`, `c`, …
- **`<description>`** — what the analysis is, including the covariates it controls for.

```bash
cd /data/proj_cfs/secondlevel
mkdir model_2a_casecontrol_cov_scanner      # firstlevel model_2_basic, case-control, scanner as covariate
```

The point is that the first-level model is otherwise invisible from the second-level name, and it is the thing most likely to change underneath an analysis — a refit, a different noise model, a different HPF. Two second-level results are only comparable if they share it.

Use the same convention for the scripts inside, so a script names its model too:

```
<proj>_secondlevel_m<firstlevel number><letter>_s<step>_<template name>.m
```

e.g. `cfs_secondlevel_m2a_s6_prep_3a_run_second_level_regression_and_save.m`.

> **Models created before this convention keep their names.** Renaming them would break the paths recorded inside saved `.mat` files and every published report, and the datasets are DataLad-tracked. So in `proj_cfs`, for instance, `model_1_casecontrol_glm` and `model_2_casecontrol_glm_noBMI` are *second-level* indices that predate the convention and say nothing about which first-level model they used — both in fact used `firstlevel/model_1_basic`. Check `s0` if you need to know: it names the first-level options script it runs.

> **The description is a claim about the design, so keep it true.** `_cov_scanner` means scanner is in the model and nothing else is. If you add a covariate, rename the model rather than quietly widening what the name covers — otherwise two runs with different designs end up sharing a name.

### 3. Download the scripts from the LaBGAS fork of the CANlab_help_examples GitHub repo to your code subdataset and rename them

We want to include all our code in the code subdataset of our datalad superdataset, also the generic scripts, so we consistently download and rename them, like we did with the earlier prep and first-level scripts.

> **Download from the repo, never copy from another study.** It is tempting to
> copy a previous study's renamed scripts and search-replace the prefix, since
> they already carry the study-specific settings. Don't: those copies were frozen
> when they were made and have drifted. Measured on 2026-10-01, one study's
> second-level copies were 66, 144, 460 and 628 lines behind the current
> templates - and the 460 and 628 are `core_scripts_to_run_without_modifying`, so
> more than half of each current script was missing, along with two fixes already
> made upstream. Download fresh, then port only the genuinely study-specific
> values from the old copy, checking the template's own history
> (`git log -L '/^<option> /,+1:<file>'`) to tell a real study choice from a
> former default that has since moved on.

Which scripts you will use depends on your study-specific aims and hypotheses, but there are a number of scripts that should always be run first to set up second-level analysis.

**IMPORTANT NOTES:**

1. always create a model-specific directory in your secondlevel directory in your code subdataset, with the same name as the corresponding model-specific directory in your firstlevel subdataset, and include a model index (`m1`, etc.) in your script name;
2. if you want to run several second-level models based on the same firstlevel data (for example with and without second-level covariates, different types of analyses, etc.), you can make different copies of the same script (with letters as index, e.g. `s6a`, `s6b`) and use options built into the scripts to add a suffix to the saved .mat files!

Example for the first script:

```bash
cd /data/proj_erythritol/proj_erythritol_4a/code
mkdir secondlevel
cd secondlevel
mkdir model_1_conds_pmods
cd ..
datalad download-url -m "downloading second level prep script from LaBGAS fork of CANlab_help_examples Github repo" -d . --path=secondlevel/model_1_conds_pmods/ery_4a_secondlevel_m1_s0_a_set_up_paths_always_run_first.m https://raw.githubusercontent.com/labgas/CANlab_help_examples/master/Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/a_set_up_paths_always_run_first.m
```

**NOTE:** we keep the original name of the script in CANlab_help_examples as the last part of the name of our study-specific script, to keep things consistent and easy to trace back. However, sometimes the length of the name may exceed Matlab's 63-character limit, in which case you need to shorten it.

Save this modification of the subdataset to your superdataset:

```bash
cd /data/proj_erythritol/proj_erythritol_4a
datalad save -m "code subdataset: downloaded second level prep script from Github"
```

### 4. Check the script(s) and make study-specific adaptations where needed

When copying the html address of a script from Github, you need the *raw* version (look for the "raw" button next to the file). See the [`README.md`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/README.md) of this script folder for the full script reference and workflow order.

Scripts under `b_copy_to_local_scripts_dir_and_modify/` are always study-specific and need to be copied and adapted; scripts under `core_scripts_to_run_without_modifying/` are largely generic and typically only need small, targeted adaptations (or none at all). The table below gives the typical order of execution and a short description of each script.

#### Re-running prep_2 or prep_3 destroys the signature results

`prep_4_apply_signatures_and_save` appends `DAT.SIG_conditions` and
`DAT.SIG_contrasts` to `image_names_and_setup.mat`. `prep_2` and `prep_3` rebuild
`DAT` from `prep_1`/`prep_1b` and write it back with

```matlab
save(savefilename, '-append', 'DAT');
```

`-append` replaces the whole `DAT` variable, so the in-memory copy — which has no
`SIG_*` fields — overwrites the stored one and the signature results are gone. No
error, nothing in the published report, and the loss is only visible later when a
signature script finds no data to read.

This is not hypothetical: `proj_moodbugs` `model_1b_basic` lost its entire
signature analysis this way. `prep_4` ran and published on 2026-09-08; `prep_2`
and `prep_3` were re-run on 2026-09-09; `image_names_and_setup.mat` has carried no
`SIG_*` fields since, while the `prep_4` html report still sits in `results/html`
suggesting the analysis exists.

`prep_2` and `prep_3` now warn when this is about to happen, naming the fields
being discarded. The warning deliberately does **not** restore them: the image
objects have just been rebuilt, so any signature response computed from the
previous ones is stale, and silently keeping a stale value is worse than losing
it. **The rule is simply: any time you re-run `prep_2` or `prep_3`, re-run
`prep_4` and everything downstream of it.**

#### Eleven traps when adapting a template

Traps 1, 2, 3, 6, 7 and 8 fail *silently* — the script runs to completion and publishes a
report, but the analysis is not the one you specified. Between them they account
for eight wrong-but-clean runs during recent model builds, so they are worth
knowing before you edit anything. Traps 4, 5, 10 and 11 are the exception: they raise an
error or print a visibly wrong label, but all point away from the real cause.
Traps 6 to 9 were found during the discoverie model_2h build, trap 10 during model_2i,
and trap 11 during the bitter-reward model_3/model_4 mask rebuild.

**1. Where you put your option overrides.** Set every study option by
**replacing the template's own assignment line, in place**. Do not add a block
of settings after the `a_set_up_paths_always_run_first` (`s0`) call, which is
the intuitive place to put them and is wrong:

```matlab
% WRONG - silently discarded
mystudy_secondlevel_m3_s0_a_set_up_paths_always_run_first;
results_suffix = 'vox_gm';        % s0 runs a2, and the template reassigns
pheno_file     = 'participants.tsv';   % this further down. Both are lost.

% RIGHT - edit the template's own line, where it already stands
results_suffix = 'vox_gm';   % was '' in the template
```

`s0` runs `a2_set_default_options`, which reassigns every a2 option; each core
script then reassigns its own options again in its mandatory-options block.
Anything set above those points is overwritten with no error and no warning.
This has produced a `prep_3a` variant that overwrote the results of the variant
before it (`results_suffix` reverted to `''`), an SVM that ran on another
study's phenotype file and group codes (all 14 settings reverted), and a PLS-DA
that silently analysed all five contrasts of the wrong first-level model.

After adapting a script, check it: list every variable assigned more than once
at the top level and confirm each later assignment is *guarded*
(`if ~exist('x','var')` or `if isempty(x)`), which is safe, rather than
unconditional, which clobbers.

**2. Leaving the generic `s0` call in place.** Every core script calls the path
setup, and that call must be replaced by *your study's* `s0`. Left generic, it
re-derives `resultsdir` — usually from the **first-level** model name — and
discards whatever your own setup had already set. Results then land in a
different model's directory while the published report still goes to the right
one, so the split is easy to miss; it has happened three times. The core scripts
now carry a guard that errors out if the setup call moves `resultsdir`, so this
one at least announces itself:

```
PATH SETUP MOVED THE RESULTS DIRECTORY.
  before: .../secondlevel/model_3_basic/results
  after : .../secondlevel/model_1_basic/results
```

If you see that error, replace the `a_set_up_paths_always_run_first` call in
that script with your study's own `s0`. Note the guard needs both of its lines —
if you copy scripts with a generator, make sure
`resultsdir_before_setup = '';` survives alongside the `if exist(...)` line
below it, or the guard itself will crash on a standalone (interactive) run.


**3. Output filenames that do not include everything that varies.** A results
table is usually named from the metric, the scaling and the contrast. If you run
the same script twice over a *different* subset — the six-signature panel, then
an NPS positive/negative decomposition — none of those three change, so the
second run silently overwrites the first. Nothing errors; you are simply left
with one table where you expected two. `h_signature_responses_group_diff` now
takes an optional `sig_results_tag`, empty by default, appended to both the
`.csv` and the `.mat`. Set it whenever a script is run more than once over the
same contrast. The general rule: if two runs of a script differ in a way the
filename does not encode, the filename is wrong, not the run.

**4. `isempty` on a CANlab object array.** Several results fields hold an *array*
of objects — `parcelwise_stats.BF`, for instance, is a `1 x nregressors`
`statistic_image`. Writing the obvious test

```matlab
if ~isempty(results{c}.BF)          % WRONG for an object array
```

dispatches to `image_vector/isempty`, whose body is
`isempty(obj.dat) || isempty(obj.volInfo) || ...`. With an array, `obj.dat`
expands into a comma-separated list, so `isempty` is called with *n* arguments
and the script dies with `Too many input arguments` — pointing at a line inside
CanlabCore rather than at yours. Use `numel(x) > 0` instead. The line reads as
completely ordinary MATLAB, and `checkcode` cannot see it.

**5. Assuming `DAT` is in the workspace.** Only the `prep_*`/`c2*` chain loads
`image_names_and_setup.mat`. The decoding and PLS/ENet scripts never do, so
`exist('DAT','var')` is false there and any `DAT.`-guarded branch takes its
fallback on *every* run. This is how the SVM scripts printed
`contrast 1 (<name unavailable>)` for months: the lookup existed precisely so a
contrast mismatch would be visible, and it never once resolved. If a script needs
`DAT`, load it explicitly from `resultsdir` rather than testing for it.


**6. Setting an option BELOW the line that consumes it.** Distinct from trap 1,
and harder to see: the variable *is* defined before use, just with the wrong
value, because the assignment you think is the setting sits under the consumer.
`results_tag` is built into `tdt_resultsdir` at the `% OUTPUT DIRECTORIES` block
near the top of the decoding script. An assignment placed further down - beside
`scaled_contrast_dir`, say - is read after the directory has already been
decided, so the tag silently does nothing and every variant writes to
`TDT/<contrast>/<mode>`, overwriting the last. Eleven runs did exactly this
before it was noticed; the printed statistics were unaffected (results are
always recomputed) but the saved maps were lost. `clean/set_after_use.py` flags the
pattern *definition -> use -> top-level setting*. It is advisory rather than a
gate: a variable legitimately reused for a second output (`savefilename`,
`figtitle`) trips it too, so expect a handful of benign hits per model.

**7. A constant column in a `custom` design.** With
`design_matrix_type = 'custom'`, `prep_3a` puts EVERY column of
`DAT.BETWEENPERSON.contrasts{c}` in the design; `nuisance_covs` only *labels*
columns, it does not select them. **`covs2use` is the switch that selects.**
This matters when a `subject_filter` makes a covariate constant - restrict to
one site and the centre dummies become all-zero. The design checker then reads
a constant column as a manually added intercept, prints

```
Warning: An intercept appears to be added manually...
Warning: Skipping this contrast.
```

and the script **saves empty results and exits 0** with a clean-looking report.
Set `covs2use = {'group'}` (plus whatever genuinely belongs) whenever the covs
table carries anything the design should not.

**8. A mask that is named but not present.** `prep_3a` guards its mask block on
`exist(maskname_glm,'file')`. A missing file does not error - masking is simply
skipped, one line says *"Showing voxelwise results without masking"*, and the
run continues on the whole volume. The per-voxel GLM is unaffected, but any
FWE inference is then computed against the wrong search volume. Check the voxel
count in the report against what the mask should give.

**9. `covs2use` also decides what reaches `roi_means_table`.** The same switch
subsets the table appended to the ROI means, which is what PLS-DA and Elastic
Net read. Restricting the design to `{'group'}` therefore removes the centre
column those pipelines need for fold-wise residualising, and they fail with
*"covariate_names not found in roi_stats table"*. Where a `prep_3a` run exists
only to generate features, widen `covs2use` - its own GLM output is not the
model's result, and the ROI means come from `apply_parcellation`, independent
of the design.

**10. A model whose sample IS a subset.** `prep_2` subsets
`DAT.BETWEENPERSON.group` itself, using the exclusion mask it builds from
`subjs2exclude_data`. That assumes `prep_1b` always built the design on the
**full** subject list. It is a fair assumption for a model that analyses
everyone, and wrong for one whose sample is a subset by definition — patients
only, one site only, completers only. Build the design on 96 subjects in
`prep_1b`, and `prep_2` indexes it with the 158-element mask:

```
The logical indices in position 1 contain a true value outside of the array bounds.
Error in ..._prep_2_load_image_data_and_save (line 174)
    DAT.BETWEENPERSON.group = DAT.BETWEENPERSON.group(idx_include,:);
```

The error names `prep_2`, but nothing is wrong there — the mismatch was created
in `prep_1b`, one script earlier. Worse, the unguarded version would *silently
mis-align* rather than error whenever the two lengths happen to be compatible.
Note also that `prep_2` subsets only `.group` and `.BEHAVIOR.behavioral_data_table`;
the design tables in `.BETWEENPERSON.conditions{}` / `.contrasts{}` are never
touched, so `prep_1b` is their only author and must build them on the retained
sample regardless.

The template now decides by length — full length means subset, retained length
means `prep_1b` already did it, anything else errors with both counts named —
and separately checks the design tables against the retained count rather than
letting `prep_3a` discover the mismatch. Either convention works, so long as
`prep_1b` and `prep_2` agree on which one is in force.

**11. An atlas granularity level with no labels.** The mask scripts in
LaBGAScore `atlas_mask_tools/` select parcels at up to three granularity levels
of the same atlas — `labels1`/`labels2`/`labels3`, read at
`granularity1`/`granularity2`/`granularity3` (for `canlab2024_fine_2mm`,
`labels_2` finest through `labels_4` coarsest). Most masks need only one or two
of them, and the obvious way to switch a level off is to empty it. Before
`LaBGAScore_atlas_binary_mask_from_atlas.m` v3.3 that did not work:

```
Error using atlas/threshold
Empty or invalid .probability_maps. Cannot threshold
```

`select_atlas_subset` loops over the strings it is handed, so `{}` matches
nothing and returns a 0-region atlas, which `threshold` then rejects. The error
names `threshold`, but nothing is wrong there — and a per-block `isempty` guard
would still not have been enough, because the merge seeded unconditionally from
the first level, so a mask whose *first* level is the empty one failed a second
way.

Two related failures in the companion script,
`LaBGAScore_atlas_rois_from_atlas.m`, were silent rather than loud. A
`while roi_counter < nr_roisN` wrapper around each level's `for` loop would
**hang forever** when `labelsN` was emptied but `roi_bilateral_idxN` was left
behind (`nr_roisN` stays positive and nothing increments `roi_counter`), and
would **skip a level entirely** when it held exactly one unilateral ROI, since
`1 < 1` is false.

Since v3.3 / v1.6, empty a level with `labelsN = {}` — and in the ROI script
empty `roi_namesN` and `roi_bilateral_idxN` with it, since the three must hold
equal numbers of entries or the script errors naming all three counts. Emptying
every level errors rather than writing a mask of nothing.

The same pass added a check for the subtler version of this trap: **a label that
matches nothing at the level you asked for**. Labels are matched by substring
and within one level only, so a label that exists in the atlas at a different
granularity contributes no parcels and, before v3.3, did so in silence. In the
bitter-reward model_4 mask, `insula_anterior_L` and `insula_operculum_L` exist
in `canlab2024_fine_2mm` only at `labels_4` while the script requested them at
`labels_3` — two of the six requested labels silently doing nothing. This now
errors, naming the level and the offending strings; `strict_labels = false`
downgrades it to a warning.


| # | Script | Description |
|---|---|---|
| 1 | [`a_set_up_paths_always_run_first`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/a_set_up_paths_always_run_first.m) | Straightforward, mostly generic script defining the path of, and creating subdirs within, your model-specific second-level directory — the second-level equivalent of `LaBGAScore_prep_s0_define_directories.m`. The only study-specific modification needed is the reference to the correct prep and firstlevel scripts for the model, and to the correct secondlevel script to set the options (`<study_name>_prep_s0_define_directories.m`, `<study_name>_firstlevel_<mx>_s1_options_dsgn_struct.m`, `<study_name>_secondlevel_<mx>_s1_a2_set_default_options.m`). Must be run each time before running any of the following scripts; also creates the output dirs of the second-level GLM when you modify the model name. |
| 2 | [`a2_set_default_options`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/a2_set_default_options.m) | Sets default options for all core secondlevel scripts, organized into one section per script; see comments in code for more info, and the [CANlab documentation in repo](https://github.com/labgas/CANlab_help_examples) and [canlab.github.io](https://canlab.github.io/). Automatically called by `a_set_up_paths_always_run_first`. Always copy to your study/model-specific code subdataset before editing — never edit the checked-in repo copy. |
| 3 | [`prep_1_set_conditions_contrasts_colors`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/prep_1_set_conditions_contrasts_colors.m) | Defines `DAT.conditions`, `DAT.contrasts`, and `DAT.colors` (the core design specification used by every later script) and saves them with DSGN to `image_names_and_setup.mat`. A worked example from one LaBGAS study, not a generic template — study-specific modifications will typically be extensive. |
| 4 | [`prep_1b_prep_behavioral_data`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/b_copy_to_local_scripts_dir_and_modify/prep_1b_prep_behavioral_data.m) | Optional script that attaches behavioral/non-imaging data to DAT: reads .tsv phenotype files, computes z-scored condition-/contrast-level ratings into `DAT.BEHAVIOR`, and populates `DAT.BETWEENPERSON` group/condition/contrast tables for between-subject covariates. Like `prep_1_`, a worked example, not a generic template. Prior to running, make sure the `participants.tsv` file is structured correctly and contains all the subjects. |
| 5 | [`prep_2_load_image_data_and_save`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_2_load_image_data_and_save.m) | Loads first-level beta/con images into `fmri_data_st` objects, runs QC (with plots if requested), z-scores them, and saves both raw and scaled versions (`data_objects.mat` / `data_objects_scaled.mat`). Inspect the QC plots in the html report before proceeding to `prep_3_`. Run it via `labgascore_run_headless.sh` or `LaBGAScore_prov_publish` (see step 5), followed by a manual `datalad save`. **NOTE:** when publishing *interactively*, keep your cursor in a window other than the one running Matlab, or Matlab may snap the same figure more than once and mess up the report. This does not apply to headless runs, where figures are printed rather than captured from the screen. |
| 6 | [`prep_3_calc_univariate_contrast_maps_and_save`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3_calc_univariate_contrast_maps_and_save.m) | Calculates within-person contrast images from `prep_2`'s raw and z-scored condition images, plus an l2norm-rescaled variant, runs QC on all three, and saves them to `contrast_data_objects.mat`. Inspect the QC output before proceeding to `prep_3a_` or other downstream scripts. |
| 7 | [`prep_3a_run_second_level_regression_and_save`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3a_run_second_level_regression_and_save.m) | Runs second-level regression (voxel-wise via `regress()`, or parcel-wise/robust via `robfit_parcelwise()`) for each contrast/condition in DAT, optionally converts t-maps to BayesFactor maps, optionally runs cross-validated MVPA regression on continuous covariates, and saves the results. Publish `c2a_second_level_regression` afterward for thresholded results. Adaptations should only be necessary if you want to run several second-level GLM analyses within the same model (e.g. with/without covariate control) — in that case, make copies with letters as indices (`s6a`, `s6b`, etc.) and add the necessary lines of code to overwrite the options set in `a2_set_default_options.m`. **NOTE:** in that case, run this script followed immediately by the next one for each model, rather than this script first for all models, to avoid confusion of the `regression_stats_results` variable name in the Matlab workspace, or load the correct `regressions_stats_and_maps.mat` file corresponding to the model you want to display using the next script. Within a model, you can use multiple `prep_3a` scripts to run analyses with different covariates, provided they are included in the DAT structure defined in `prep_1` and `prep_1b`; to include other/new covariates, use a new/different model (start again from `a_set_up_paths_always_run_first`). Run it via `labgascore_run_headless.sh` or `LaBGAScore_prov_publish` (see step 5), followed by a manual `datalad save`. |
| 8 | [`c2a_second_level_regression`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2a_second_level_regression.m) | Displays the thresholded second-level regression results generated by `prep_3a_run_second_level_regression_and_save.m`. See that script's documentation for available options. |
| 9 | [`prep_3c_run_SVMs_on_contrasts_masked`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3c_run_SVMs_on_contrasts_masked.m) | Runs second-level support vector machine classification for each contrast in `DAT.contrasts`, plots uncorrected result montages, and saves the results. Publish `c2_SVM_contrasts_masked` afterward for thresholded results (after bootstrapping/searchlight analysis). Adaptations should only be necessary if you want to run several second-level SVM analyses within the same model (e.g. with/without the built-in scaling options, or with different cross-validation settings) — in that case, make copies with letters as indices (`s6a`, `s6b`, etc.) and add the necessary lines of code to overwrite the options set in `a2_set_default_options.m`. |
| 10 | [`c2_SVM_contrasts_masked`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2_SVM_contrasts_masked.m) | Displays the thresholded SVM results generated by `prep_3c_run_SVMs_on_contrasts_masked.m`. See that script's documentation for available options. |
| 11 | [`prep_3g_create_fmri_data_runwise_contrast_object`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3g_create_fmri_data_runwise_contrast_object.m) | Creates and saves an `fmri_data_st` object of runwise contrast images (difference between two specified condition beta images per run) from firstlevel results, matched to QC-passing runs with non-missing behavioral outcomes from the phenotype file, after sanity-checking that runs/ratings/image names line up. |
| 12 | [`prep_3f_create_st_object`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_3f_create_st_object.m) | Creates and saves an `fmri_data_st` object of single-trial con images from firstlevel results (v4.0). Each trial is matched to its design column, con image, VIF and events row (same run, condition and onset), exactly once, or the script stops and lists the problems; trials with VIF ≥ threshold are dropped. Adds `subject`, `condition`, `group` and optional baseline-corrected outcome columns. Objects made with v3.x must be rebuilt: v3.4 could pair a trial's image with another trial's rating. Inspect the VIF plots in the html report. |
| 13 | [`c2f_run_MVPA_regression_st`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2f_run_MVPA_regression_st.m) | Single-trial regression on the `prep_3f` object (v7, engine `mvpa_st_predictive_model`): nested lasso-PCR or PCR with folds grouped by subject; reports r overall, within and between subjects, each with its own permutation test; subject bootstrap of the weights with stability selection; source reconstruction. Options for in-fold covariates, an alternative outcome column and a one-group subset. |
| 14 | [`c2g_run_mediation_st`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2g_run_mediation_st.m) | Multilevel (within-person) multivariate (PDM) mediation on the `prep_3f` single-trial object, via CANlab's `multivariateMediation`: X = the trial's condition as coded in `contrasts_pdm`, M = the single-trial image, Y = the trial's outcome; optional bootstrapping and source reconstruction. **Rerun PDM results from versions before v3.0**: their X was constant. |
| 15 | [`c2h_run_mediation_betweenperson`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/c2h_run_mediation_betweenperson.m) | Runs multivariate (PDM) mediation on a SECOND-LEVEL contrast rather than on single trials: the mediator is the per-subject contrast image from `prep_3`, the outcome a between-subject variable from `prep_1b`. Use this when the mediation question is between subjects; use `c2g` when it is within subject across trials. Options end in `_pdm_bp` (v1.2); supports covariate residualisation of the mediator (`covs_pdm_bp`), seeded bootstrap inference on the weights and masking of the mediator before the PDM. **NOTE:** inference on the path coefficients is deliberately NOT reported — path a is fixed positive by the method, so testing its sign is not meaningful. |
| 16 | [`prep_4_apply_signatures_and_save`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/prep_4_apply_signatures_and_save.m) | Calculates selected CANlab signature responses (via `apply_all_signatures()`) for all conditions/contrasts in DAT and saves them to `DAT.SIG_conditions`/`DAT.SIG_contrasts`; additionally computes NPS subregion responses via `apply_nps()` if `'nps'` is among `keyword_sigs`. Choose which signatures to analyze by looking at [this site](https://sites.google.com/dartmouth.edu/canlab-brainpatterns/multivariate-brain-signatures). |
| 17 | [`d_signature_responses_generic`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/d_signature_responses_generic.m) | Plots and tests significance of selected signature responses (from `prep_4_apply_signatures_and_save.m`) for conditions/contrasts in DAT — for individual signatures or, by default, all signatures in `keyword_sigs` — via `plugin_signature_condition_contrast_plot`. |
| 18 | [`d10_signature_riverplots`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/d10_signature_riverplots.m) | Generates cosine-similarity riverplots of signature responses (loaded via `load_image_set`) against condition and contrast images in DAT, showing statistically significant associations only. Unlike `d_signature_responses_generic.m`, works only on signature groups, not individual signatures. |
| 19 | [`h_signature_responses_group_diff`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/h_signature_responses_group_diff.m) | Runs a two-sample t-test for selected signature responses per contrast (`subsets_i_want`), plotting group differences and printing between-group statistics; optionally repeats each test adjusted for covariates named in `adjust_for_covs`, with a companion plot. Corrects across the signature family using the methods listed in `corrections_i_want` — **Benjamini-Hochberg, Storey and `adaptiveFDR` by default** since 2026-10-02, matching the correction set `prep_3a` writes into its ROI table, with `BKY` and the FWER `holmSidak` available — and writes a summary table (per-signature means, difference, t, Cohen's d, every requested correction, plus **`pi0_unadj` and `storey_reliable_unadj`** so the Storey column can be judged from the `.csv` alone) to `.csv` and `.mat`, plus violin panels of the unadjusted and adjusted responses. Group membership from `DAT.BETWEENPERSON.group` or the condition/contrast-specific fields from `prep_1b`. An NPS-subregion section reports the 8 positive and 7 negative NPS regions from `DAT.NPSsubregions` (written by `prep_4` when `'nps'` is among `keyword_sigs`), corrected over its own family via `corrections_i_want_subregions` and written to `NPS_subregion_group_diff_*.csv/.mat`. **It is gated on `do_nps_subregions`, default `false`** — not merely on the field being present, which it used to be, so the first pass decomposed NPS whether or not NPS was significant. Decomposing a null NPS retests the same null pattern a dozen more times, so run it only when NPS is significant **unadjusted** in the first pass: a second run of the same script with `subsets_i_want = {'NPSpos','NPSneg'}`, `sig_results_tag = '_NPSdecomp'` and the flag true, conventionally saved as `<prefix>_s9a_h1_NPS_decomposition`. When skipped the script prints NPS's unadjusted p and whether the decomposition is warranted. Note the family is small (8 positive, 7 negative regions), so check π₀ against the `#{p>0.05}` benchmark before reporting the Storey column — on `proj_discoverie` model_2h it gives m₀ = 2 of 8 against a benchmark of 5.26 and calls 3 regions significant where BH supports 1. |
| 20 | [`e1_corr_patterns`](https://github.com/labgas/CANlab_help_examples/blob/master/Second_level_analysis_template_scripts/core_scripts_to_run_without_modifying/e1_corr_patterns.m) | Calculates, thresholds, and plots pairwise searchlight correlation maps between all condition or contrast images in DAT via CANlab's `searchlight_correlation()` function, optionally masked/restricted to an atlas. Independent of `prep_4`/signatures. |

### 4b. If you want ROI analysis, create the ROI masks first

`doroi_analysis = true` in `prep_3a` extracts ROI averages from masks that **already
exist**, and runs the inference on them: an omnibus MANOVA across the ROI set, then a
GLM per ROI reported with both q_BH and q_Storey. Extraction and inference are a single
option — the former `doroi_glm` switch is retired, because extracting ROI averages and
then testing nothing was almost never what was wanted, and a study whose `a2` predated
that option silently got the means with no tests.

`prep_3a` does not create the masks, and until they exist the script cannot run.

Generate them with
[`LaBGAScore_atlas_rois_from_atlas.m`](https://github.com/labgas/LaBGAScore/blob/main/atlas_mask_tools/LaBGAScore_atlas_rois_from_atlas.m)
(LaBGAScore `atlas_mask_tools/`), run **from the root of your superdataset**. It combines
regions from one or more atlases and writes the result into the model's `maskdir`
(`secondlevel/<model>/masks/`, created by `a_set_up_paths_always_run_first`) as:

```
<maskdir>/<roi_modelname>_rois_<roi_set_name>.mat
```

Use the **same** `roi_modelname` and `roi_set_name` there as in `a2_set_default_options`, or
`prep_3a` will look for a filename that was never written.

<div class="canlab-note" markdown="1">
**`roi_modelname` is only a filename prefix.** The `.mat` is always loaded from the `maskdir`
of the model you are *running*, whatever `roi_modelname` says. So to reuse an ROI set
generated for another model, **copy the `.mat` into this model's `maskdir`** — pointing
`roi_modelname` at the other model is not enough. That mistake produces
`Unable to read file .../<model>/masks/<name>.mat`, which `prep_3a` now catches before the
regression starts rather than partway through.
</div>

### 5. Run script(s)

**Record which version of the dependencies you ran against.** The scripts in your `code` subdataset are frozen once you copy them, but CanlabCore, the LaBGAS fork of CANlab_help_examples and the other repos under `/data/master_github_repos` keep changing. Instead of the bare `publish` call given in each script header, use `LaBGAScore_prov_publish`. Both routes below do this for you.

If the script produces any output, perform a manual `datalad save` to the relevant subdataset and superdataset after running it.

#### Recommended: headless, from the Linux command line

See [step 2a](#2a-running-headless) for the full option list. One script:

```bash
/data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_<yourstudy> \
    -s <projname>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
    <projname>_secondlevel_m<M>_s<N>_<scriptname>
```

A whole chain, asserting that each script wrote its results, surviving logout:

```bash
setsid nohup /data/master_github_repos/LaBGAScore/clean/labgascore_run_headless.sh -d /data/proj_<yourstudy> \
    -s <projname>_secondlevel_m<M>_s0_a_set_up_paths_always_run_first \
    -s <projname>_secondlevel_m<M>_s2_prep_1_set_conditions_contrasts \
    -s <projname>_secondlevel_m<M>_s3_prep_1b_behavioral_data \
    -a data_objects.mat -a contrast_data_objects.mat -a - -a - \
    <projname>_secondlevel_m<M>_s4_prep_2_load_image_data_and_save \
    <projname>_secondlevel_m<M>_s5_prep_3_calc_univariate_contrast_maps_and_save \
    <projname>_secondlevel_m<M>_s6_prep_3a_run_second_level_regression_and_save \
    <projname>_secondlevel_m<M>_s7_c2a_second_level_regression \
    > run.log 2>&1 < /dev/null &
```

**Pass `-a` for every script that saves something.** `publish` swallows a script's error into the report and returns normally, so without the artefact check a crashed run is indistinguishable from a successful one — including a crash that happens after an hour of computation but before anything is written to disk.

**Run `prep_3a` and its `c2a` display script as one chain, in order**, as above. Running `prep_3a` for several models first and then the `c2a` scripts leaves the wrong `regression_stats_results` in the workspace; if you must, load the matching `regression_stats_and_maps*.mat` before running `c2a`.

#### Alternative: interactively, from the Matlab terminal

Use this when you want higher-resolution figures ([step 2b](#2b-setting-up-x2go-if-you-want-higher-resolution-figures)) or are debugging. Run from the Matlab command line with the **root directory of your superdataset** as the working directory:

```matlab
LaBGAScore_prov_publish('<projname>_secondlevel_m<M>_s<N>_<scriptname>', htmlsavedir)
```

**NOTE:** interactively, `publish` captures figures from the screen, so keep your cursor in another window while it runs — otherwise Matlab may snap the same figure twice and the report comes out wrong. This does not apply headless, where figures are printed rather than captured.

`LaBGAScore_prov_publish` publishes the html report at exactly the same figure resolution as before (it does not set `maxWidth`/`maxHeight`, which would permanently shrink the saved `.png` files), adds a small stylesheet so the report reads correctly on a laptop as well as a large desktop screen, and adds a Provenance section recording the commit of every dependency the script reaches, any uncommitted local changes to files it uses, and the MATLAB and SPM versions. A machine-readable copy is written to `<model>/results/notes/`, small enough to stay in git rather than git-annex.

For analyses you have **already** run, `LaBGAScore_prov_resolve_retrospective('/data/proj_<yourstudy>')` reconstructs the same record after the fact and writes it alongside the existing reports without modifying them. See [`clean/README_provenance.md`](https://github.com/labgas/LaBGAScore/blob/main/clean/README_provenance.md) in LaBGAScore.

## Publish your dataset on GIN and/or Github

**NOTE:** this is work in progress — see this [issue](https://neurostars.org/t/configuring-remotes-on-and-pushing-to-github-gin/20244) opened on Neurostars, and [this rapidly evolving section of the Datalad handbook](http://handbook.datalad.org/en/latest/basics/basics-thirdparty.html), particularly [this walkthrough](http://handbook.datalad.org/en/latest/basics/101-139-gin.html).

**NOTE:** it is highly recommended to configure your GIN siblings and repos early on and push fairly frequently, rather than waiting until your superdataset is complete, after which pushing will take a long time and be more sensitive to errors.

### [GIN](https://gin.g-node.org/G-Node/Info/wiki)

#### Automated approach

##### 1. Create an SSH key pair and a personal access token (PAT) for authentication

Follow [these instructions](https://docs.github.com/en/authentication/connecting-to-github-with-ssh) for SSH, and [these](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/creating-a-personal-access-token) for PAT; you can use the same pair for GIN and Github, but need a separate one for each computer you work on (LaBGAS server, your own laptop, etc.).

##### 2. Create siblings and GIN repos for superdataset and subdatasets

Run the following [`datalad create-sibling-gin`](http://docs.datalad.org/en/stable/generated/man/datalad-create-sibling-gin.html) command from your superdataset:

```bash
datalad create-sibling-gin labgas/proj_erythritol_4a -s gin -r --private
```

This automatically creates GIN siblings locally, as well as remote repos on GIN!

##### 3. Delete the sibling and GIN repo for sourcedata subdataset

The sourcedata subdataset contains non-pseudonymized data and should hence NEVER BE PUBLISHED!

**Delete the repo on GIN:** go to `labgas/proj_erythritol_4a-sourcedata`, click "Settings" (top right), scroll down and click "Delete this repository", type the name of the repo to confirm.

**Remove the sibling from the sourcedata subdataset:**

```bash
datalad siblings -s gin remove
```

##### 4. Add the url of the subrepos for each of the corresponding subdatasets in your superdataset

Run the following command from your superdataset — this is an example for the code subdataset only:

```bash
datalad subdatasets --contains code --set-property url https://gin.g-node.org/labgas/proj_discoverie_code
```

##### 5. Push recursively from your superdataset to GIN

```bash
datalad push --to gin -r
```

**NOTE:** no need to worry about the error for the sourcedata subdataset — it was deleted in the previous step on purpose!

**NOTE:** you may need additional flags in case of push errors, such as `--data anything -f all`. See also the ongoing [Neurostars thread](https://neurostars.org/t/datalad-push-to-gin-errors/24051) about pushing errors to GIN.

##### 6. Use datalad drop (wisely) in large subdatasets to save space

**NOTE:** only do this if you know what you are doing — RTFM and/or talk to Lukas!

Once your BIDS and derivatives (and sometimes also firstlevel) subdatasets are complete, they typically take up a lot of space. However, once pushed to GIN, a remote copy is available, which allows using [`datalad drop`](https://docs.datalad.org/en/stable/generated/man/datalad-drop.html) to remove files entirely on the server. They no longer take up space, but the symlinks are kept, and [`datalad get`](https://docs.datalad.org/en/stable/generated/man/datalad-get.html) allows retrieving them from the GIN remote if needed.

This process is nicely described [here](https://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#removing-annexed-content-entirely) in the Datalad handbook, and contrary to the sourcedata subdataset situation described above, the `--reckless availability` option is not needed since a verified remote copy exists on GIN.

As is clear from the [Datalad handbook](https://handbook.datalad.org/en/latest/basics/101-136-filesystem.html#removing-annexed-content-entirely) and the [`datalad drop` man page](https://docs.datalad.org/en/stable/generated/man/datalad-drop.html), you can choose to drop the entire subdataset, or selected files only.

##### 7. What belongs on GIN, per study — and the traps when reclaiming space

Not every study pushes everything. Three of the four current studies run a
**deliberate selective-backup policy**, so content missing from GIN is a decision
rather than a defect, and "fixing" it with `datalad push` undoes the decision.
Each study records its own policy in a `CLAUDE.md` at its superdataset root
(`/data/proj_discoverie/CLAUDE.md` and so on) — read that before touching its data.

| study | the short version |
|---|---|
| `proj_discoverie` | BIDS, firstlevel, pipeline complete. `secondlevel`: models 2h–2l + PET only. `derivatives`: PET, smoothed rest, `func/run-N/`, T1w and the `xfm` transforms — the **unsmoothed** preprocessed BOLD (465 GB) stays local-only |
| `proj_cfs` | all complete except `secondlevel`, which holds only the final models 2b/2c + masks + PET |
| `proj_moodbugs_wp2` | `derivatives`: `s6` MIST (already gzipped), the `ssub` rest images CONN reads, `anat`, `osprey`, `model_3_basic`. The **unsmoothed** preprocessed BOLD (564 GB), `FilesSPM` and the `dssub` denoised rest images all stay local-only. Other subdatasets complete |
| `proj_bitter-reward` | the reverse — GIN is the **only** copy of most BIDS/derivatives content, dropped locally |
| all four | `sourcedata` and `rsfmri` are never on GIN (sourcedata is backed up on a separate KU Leuven server; `rsfmri` has no sibling yet) |

Six things that cost real time when reclaiming space. Full detail, with measured
examples, in [`clean/README_annex_github.md`](https://github.com/labgas/LaBGAScore/blob/main/clean/README_annex_github.md) (measured examples in `clean/VALIDATION.md`),
"Reclaiming space with `git annex drop` — nine ways it goes wrong":

1. **Diff the key sets before dropping anything.** git-annex stores one copy per
   *content*, so two models holding an identical file share a key, and dropping
   via one model's path removes it from the other too. Having a local copy
   protects the model you are dropping, not the ones you are keeping.
2. **After a selective drop, push refs only** —
   `git push <ssh-url> master:master git-annex:git-annex`. A plain
   `datalad push` makes the sibling hold everything the tree references, so it
   re-uploads what you just dropped. (For *unused* content a `datalad push` is
   fine and is the right way to publish the location log.)
3. **`git annex unused` understates**, because it counts the whole branch history.
   `git annex unused --used-refspec='+refs/heads/master'` counts only the tip; on
   one subdataset that was the difference between 84 GB and 501 GB. The `+` prefix
   is required.
4. **Content that was never local is invisible to a local scan** — use
   `git annex unused --from gin` to find orphans sitting only on the remote.
5. **A directory still listed on GIN does not mean its content is there.** The
   tree tracks ~140-byte symlinks. Ask the remote:
   `git annex checkpresentkey <key> gin` (exit 0 present, 1 absent; it prints
   nothing).
6. **`git annex fix` after moving annexed files**, and never `datalad save` a tree
   with a running MATLAB job — saving makes results read-only mid-write.

One configuration wart to know about: in most subdatasets the `gin` remote's
**fetch** URL is https while its **push** URL is ssh. Pushing works, but anything
that *reads* from GIN hangs on a username prompt that never appears, and
`gin/master` remote-tracking refs are stale as a result. Get the real remote tip
with `git ls-remote "$(git remote get-url --push gin)" refs/heads/master`.

#### Manual approach — DEPRECATED

##### 1. Create an SSH key pair and a personal access token for authentication

Follow [these instructions](https://docs.github.com/en/authentication/connecting-to-github-with-ssh) for SSH, and [these](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/creating-a-personal-access-token) for PAT; you can use the same pair for GIN and Github, but need a separate one for each computer you work on (LaBGAS server, your own laptop, etc.).

##### 2. Add a GIN "superrepo" as a sibling (and common data source) to your superdataset

**NOTE:** this describes the [manual workflow](http://handbook.datalad.org/en/latest/basics/101-139-hostingservices.html#how-to-add-a-sibling-on-a-git-repository-hosting-site-the-manual-way); a new automatic workflow is described above (using `datalad create-sibling-xxx` commands, which can be combined with [`datalad siblings configure`](http://docs.datalad.org/en/latest/generated/man/datalad-siblings.html) to adapt configuration flexibly).

After creating your empty superrepo on GIN, run the following command from your superdataset:

```bash
datalad siblings add -d . --name gin --pushurl git@gin.g-node.org:/labgas/proj_discoverie.git --url https://gin.g-node.org/labgas/proj_discoverie --as-common-datasrc gin-common
```

Then make sure that annex is supported for this sibling by running:

```bash
git config --unset-all remote.gin.annex-ignore
```

##### 3. Add a GIN "subrepo" as a sibling (and common data source) for each subdataset

**NOTE:** we do **NOT** do this for the sourcedata subdataset, since we do not want it to be "datalad gettable", even for people with access to the private GIN repo!

Essentially, repeat step 2 above in a slightly simplified way for each subdataset. After creating your empty subrepo on GIN, run from your subdataset:

```bash
datalad siblings add -d . --name gin --pushurl git@gin.g-node.org:/labgas/proj_discoverie_code.git --url https://gin.g-node.org/labgas/proj_discoverie_code --as-common-datasrc gin-common-code
```

Then make sure that annex is supported for this sibling:

```bash
git config --unset-all remote.gin.annex-ignore
```

##### 4. Add the url of the subrepos for each of the corresponding subdatasets in your superdataset

Run the following command from your superdataset:

```bash
datalad subdatasets --contains code --set-property url https://gin.g-node.org/labgas/proj_discoverie_code
```

##### 5. Push recursively from your superdataset to GIN

```bash
datalad push --to gin -r
```

**NOTE:** no need to worry about the error for the sourcedata subdataset — no GIN sibling was created for it, on purpose.

##### 6. Clone the entire superdataset or subdatasets wherever you like

**NOTE:** this may also be easier with the new approach described above, but that has not been tested.

**Using datalad commands:**

```bash
datalad clone https://gin.g-node.org/labgas/proj_discoverie
```

If you want a subdataset with annexed files downloaded to your computer:

```bash
datalad get -d . BIDS
```

However, this generates errors due to the fact that the configuration for the siblings of the cloned dataset differs from the original dataset that was pushed to GIN. This can be solved by manually editing `.git/config` of the cloned (sub)dataset to match the info on the remotes from the original dataset on the server — specifically, copy the `annexurl`, `pushurl`, and `annex-uuid` lines of the `gin` remote of the original local dataset to both the `origin` and `gin-common-*` remotes of the cloned dataset, and, importantly, set `annex-ignore` to `false`.

Here is an example for the BIDS subdataset:

```bash
cd BIDS
nano .git/config
```

```ini
[core]
        repositoryformatversion = 0
        filemode = true
        bare = false
        logallrefupdates = true
[remote "origin"]
        url = https://gin.g-node.org/labgas/proj_discoverie_BIDS
        fetch = +refs/heads/*:refs/remotes/origin/*
        annexurl = git@gin.g-node.org:/labgas/proj_discoverie_BIDS.git
        pushurl = git@gin.g-node.org:/labgas/proj_discoverie_BIDS.git
        annex-uuid = de666db2-5da4-475f-a8ce-c34adf5e09e0
        annex-ignore = false
[branch "master"]
        remote = origin
        merge = refs/heads/master
[annex]
        uuid = f6c28cb9-43ae-4b71-b21b-6bda8c91ada8
        version = 8
[filter "annex"]
        smudge = git-annex smudge -- %f
        clean = git-annex smudge --clean -- %f
[remote "gin-common-bids"]
        url = https://gin.g-node.org/labgas/proj_discoverie_BIDS
        fetch = +refs/heads/*:refs/remotes/gin-common-bids/*
        annexurl = git@gin.g-node.org:/labgas/proj_discoverie_BIDS.git
        pushurl = git@gin.g-node.org:/labgas/proj_discoverie_BIDS.git
        annex-uuid = de666db2-5da4-475f-a8ce-c34adf5e09e0
        annex-ignore = false
```

This enables `datalad get`:

```bash
datalad get .
```

However, there should be a more elegant solution, especially as this needs to be done for the superdataset and all subdatasets (at least the ones with annexed content) if you want to `datalad get` the latter into the superdataset.

**Using gin commands:**

An alternative to `datalad clone` is to use [gin commands](https://gin.g-node.org/G-Node/Info/wiki/GIN+CLI+Help), specifically `gin get` (the gin equivalent of `datalad`/`git clone`). `gin get-content` gets all the (annexed) files in your local repo and is hence the equivalent of `datalad get`.

This works perfectly for the subdatasets, and contrary to `datalad clone`, the annex config is correctly preserved! However, when `gin get`ting the superdataset, `gin get-content` for the subdatasets does not immediately work. There is a fairly easy workaround using gin commands and minor edits to `.git/config` of the superdataset:

```bash
cd ..   # superdataset root
rm -r BIDS
gin get labgas/proj_discoverie_BIDS
mv proj_discoverie_BIDS BIDS
nano .git/config
```

Add info on the BIDS submodule:

```ini
[submodule "BIDS"]
        active = true
        url = https://gin.g-node.org/labgas/proj_discoverie_BIDS
        path = ./BIDS
```

`Ctrl+O`, `Ctrl+X`.

**NOTE:** it is not clear whether this step is really needed, since the information on submodules/subdatasets is already correctly stored in the `.gitmodules` file under the root of the superdataset, but it definitely does not harm to make these two files consistent.

```bash
cd BIDS
gin get-content .
```

**NOTE:** this last step is only needed for subdatasets with annexed content, hence not for `code` or `mriqc`, for example.

### Github

**NOTE:** Github does not support large files nor annexed content, so it is less convenient than GIN, but it is more widely known, so we want our dataset — and particularly the code subdataset — available on Github as well, preferably in a clonable way (through a link to the common data source on GIN).

#### 1. Add a Github "superrepo" as a sibling to your superdataset

Like for GIN, currently only the manual approach works reliably, so create an empty (i.e. no license, no README, no .gitignore) data repo on Github first, then run the following command from your superdataset:

```bash
datalad siblings add -d . --name github --url https://github.com/labgas/proj_discoverie.git
```

#### 2. Add a Github "subrepo" as a sibling to your code subdataset

Create an empty repo on Github first, then run the following command from your code subdataset:

```bash
cd code
datalad siblings add -d . --name github --url https://github.com/labgas/proj_discoverie_code.git
```

#### 3. Push recursively from your superdataset to Github

```bash
cd ..
datalad push --to github -r
```

**NOTE:** no need to worry about the errors for most subdatasets — no Github sibling was created for them on purpose, since they are all on GIN anyway, and we do not want them public prior to publication (private repos are not free on Github, contrary to GIN).

**NOTE:** cloning works from Github as from GIN, including the workarounds for the remote config explained above, at least while we are awaiting a more elegant solution — this is being worked on with the Datalad developers.
