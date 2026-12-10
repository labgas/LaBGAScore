# Adding a Docker-only tool as a DataLad container (worked example: chp-seg)

## Contents

- [Why this guide](#why-this-guide)
- [1. Build a singularity image from Docker Hub](#1-build-a-singularity-image-from-docker-hub)
- [2. Inspect the image before registering it](#2-inspect-the-image-before-registering-it)
- [3. Register the image with datalad containers-add](#3-register-the-image-with-datalad-containers-add)
- [4. Run the container with datalad containers-run](#4-run-the-container-with-datalad-containers-run)
- [5. Troubleshooting](#5-troubleshooting)

## Why this guide

For BIDS apps such as mriqc and fMRIPrep, we pull ready-made singularity images from the ReproNim collection, and the standard `call-fmt` from the [LaBGAS fMRI analysis workflow](https://github.com/labgas/LaBGAScore/blob/main/LaBGAS_fMRI_analysis_workflow.md) works out of the box:

```bash
--call-fmt 'singularity run --cleanenv -B "$PWD,/data/singularity/:/data/singularity/" {img} {cmd}'
```

Many other tools are **only distributed as a Docker image** on Docker Hub, and are not BIDS apps. Those usually need a custom `call-fmt`, because they:

- may have no (working) runscript, so `singularity run` does not start the tool;
- often read from and write to **fixed folders inside the container** (e.g. `/data/in` and `/data/out`) instead of taking paths as arguments;
- cannot follow our **git-annex symlinks** once a single subject folder is mounted;
- rely on environment variables (e.g. `PATH`) that `--cleanenv` removes.

This guide walks through how to diagnose and fix each of these, using the choroid plexus segmentation tool [chp_seg](https://github.com/Center-of-Imaging-Biomarker-Development/chp_seg) (Docker image `kilianhett/chp_seg:1.0.2`) as the worked example.

**NOTE:** we use singularity rather than docker on the lab server, since docker leads to permission issues. Docker images can be converted to singularity images directly, without docker being installed.

## 1. Build a singularity image from Docker Hub

Build the `.sif` image directly into the `pipeline` subdataset of your study:

```bash
cd /data/proj_<study>/pipeline
singularity build chp_seg_1.0.2.sif docker://kilianhett/chp_seg:1.0.2
```

**NOTE:** always include the version tag (`:1.0.2`) and put it in the filename, never use `:latest`. This keeps your analysis reproducible.

**NOTE:** this image is ~7.6 GB, so the build takes a while.

## 2. Inspect the image before registering it

**Do NOT** assume the README of the tool is correct or that `singularity run` works. Spend five minutes inspecting the image first; it saves you many failed `containers-run` attempts.

### 2a. Check the runscript (entrypoint)

```bash
singularity inspect --runscript chp_seg_1.0.2.sif
```

Look for the `OCI_ENTRYPOINT` and `OCI_CMD` lines. For chp-seg:

```
OCI_ENTRYPOINT='"./serialize_process"'
OCI_CMD=''
```

So the entrypoint is a **relative** path (`./serialize_process`), which only works if the working directory inside the container is `/app`. Singularity does not set this automatically, which is why `singularity run` fails.

### 2b. Look at the files inside the image

```bash
singularity exec chp_seg_1.0.2.sif ls -la / /app
```

For chp-seg this shows:

- `/app/serialize_process`: the entrypoint script. **NOTE:** the chp_seg README calls it `serial_process`, which is a typo!
- permissions `-rwxrwxr--`: only root can *execute* it, but everyone can *read* it. So we cannot run `./serialize_process` directly, but we can pass it to an interpreter.

### 2c. Check the interpreter of the entrypoint script

```bash
singularity exec chp_seg_1.0.2.sif head -3 /app/serialize_process
```

For chp-seg the first line is `#!/usr/bin/python3`, so it is a Python script that must be started with `/usr/bin/python3` (**not** `bash`, and **not** `/app/venv/bin/python`, which does not exist in this image).

### 2d. Check where the tool's dependencies live, and the `PATH`

```bash
singularity exec chp_seg_1.0.2.sif sh -c 'echo $PATH; ls /opt'
singularity exec chp_seg_1.0.2.sif sh -c 'ls /opt/ANTs/bin | grep N4; which N4BiasFieldCorrection'
```

For chp-seg, ANTs is installed in `/opt/ANTs/bin`, but that folder is **not** on the `PATH` inside the singularity container. The script calls `N4BiasFieldCorrection` by name only, so it fails unless we add `/opt/ANTs/bin` to the `PATH` ourselves.

### 2e. Read the tool's documentation for input/output conventions

The chp_seg README shows that the tool:

- reads all images matching `--name_pattern` from the fixed folder `/data/in`;
- writes its output to the fixed folder `/data/out`;
- takes `--sequence_type T1|T2|FLAIR`, `--name_pattern <pattern>` and `--overwrite True|False` (default `False`) as arguments;
- runs on CPU only and needs at least 6 GB RAM.

## 3. Register the image with datalad containers-add

Run `containers-add` **inside the `pipeline` subdataset**, then `datalad save` twice: in `pipeline` (to track the image itself, which `containers-add -i` does not save) and in the superdataset:

```bash
cd /data/proj_<study>/pipeline
datalad containers-add chp-seg -i chp_seg_1.0.2.sif \
  --call-fmt 'mkdir -p "{{outputs[0]}}" && singularity exec --cleanenv --env PATH=/opt/ANTs/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin --pwd /app -B "$PWD/{{inputs[0]}}:/data/in,$PWD/{{outputs[0]}}:/data/out,$PWD/BIDS/.git:/.git,/data/singularity/:/data/singularity/" {img} /usr/bin/python3 ./serialize_process {cmd}'
datalad save -m "add chp-seg 1.0.2 container to pipeline"

cd /data/proj_<study>
datalad save -m "add chp-seg 1.0.2 container to pipeline"
```

**IMPORTANT NOTE:** if you forget either `datalad save`, `containers-run` will refuse to run with `run(impossible): ... clean dataset required`.

**NOTE:** to change the `call-fmt` of a container you already added, rerun the same command with `--update`, and save both again.

### 3a. What each part of the call-fmt does, and why

| Part of the call-fmt | Why it is needed |
|---|---|
| `mkdir -p "{{outputs[0]}}" &&` | singularity can only bind folders that already exist on the host. This creates `derivatives/chp-seg` before singularity starts (only needed on the very first run). |
| `singularity exec` (instead of `run`) | the image's runscript does not work (relative entrypoint, not executable for us), so we skip it and start the tool explicitly. |
| `--cleanenv` | do not leak your host environment variables into the container (standard LaBGAS practice). |
| `--env PATH=/opt/ANTs/bin:...` | `--cleanenv` leaves a default `PATH` without `/opt/ANTs/bin`, so `N4BiasFieldCorrection` is not found. We set the `PATH` explicitly. |
| `--pwd /app` | the tool uses relative paths (`./serialize_process`, `run_segmentation.py`, `module_ai/`), so the working directory must be `/app`. |
| `-B "$PWD/{{inputs[0]}}:/data/in"` | mounts the folder you pass to `containers-run -i` at the fixed input location `/data/in`. |
| `-B "$PWD/{{outputs[0]}}:/data/out"` | mounts the folder you pass to `containers-run -o` at the fixed output location `/data/out`. |
| `-B "$PWD/BIDS/.git:/.git"` | makes git-annex symlinks resolvable inside the container (see [3b](#3b-why-bind-bids-git-to-git)). |
| `-B /data/singularity/:/data/singularity/` | standard LaBGAS bind of the shared singularity folder. |
| `{img}` | replaced by datalad with the path to the `.sif` image. |
| `/usr/bin/python3 ./serialize_process` | the interpreter from the script's `#!` line plus the entrypoint. Calling it via the interpreter works around the missing execute permission. |
| `{cmd}` | replaced by the command string you give to `containers-run` (the tool's arguments). |

#### Why double braces: `{{inputs[0]}}` and `{{outputs[0]}}`

datalad fills in the `call-fmt` in **two rounds**:

1. `containers-run` fills in `{img}` and `{cmd}`. Double braces `{{...}}` are turned into single braces in this round, so they survive.
2. `datalad run` then fills in `{inputs[0]}` and `{outputs[0]}` with the first path you gave to `-i` and `-o`.

This way, **every run binds a different subject's `anat` folder** to `/data/in`, while the `call-fmt` stays the same. `/data/out` is always `derivatives/chp-seg`: chp-seg itself creates one subfolder per image there (`sub-XXX_ses-XX_T1w/`).

**NOTE:** `$PWD` is the directory you run `containers-run` from, and `{inputs[0]}`/`{outputs[0]}` are relative to it. So always run `containers-run` from the **superdataset root** (`/data/proj_<study>`).

#### 3b. Why bind `BIDS/.git` to `/.git`

In our datasets, image files are git-annex **symlinks**, e.g.:

```
sub-XXX_ses-01_T1w.nii -> ../../../.git/annex/objects/Zk/vG/MD5E-.../MD5E-....nii
```

Inside the container, the anat folder is mounted at `/data/in`, so the relative link `../../../.git/annex/...` resolves to `/.git/annex/...`, which does not exist. Binding the BIDS subdataset's `.git` folder to `/.git` makes the symlinks point to the real data again, **without unlocking or copying anything**.

**NOTE:** this works for both `sub-XXX/ses-YY/anat` (links start with `../../../`) and `sub-XXX/anat` (links start with `../../`), because going up from `/data/in` always ends at `/`.

**NOTE:** check that `BIDS/.git` is a real folder (`ls -ld BIDS/.git` shows `drwx...`) and not a text file pointing elsewhere. If it is a file, this trick does not work.

## 4. Run the container with datalad containers-run

### 4a. One subject

#### Check which arguments the tool takes

Before your first run, print the tool's help. You don't need datalad for this: call the script directly with `singularity exec`, using the same `--pwd` and interpreter as in the `call-fmt`:

```bash
singularity exec --cleanenv --pwd /app /data/proj_<study>/pipeline/chp_seg_1.0.2.sif /usr/bin/python3 ./serialize_process --help
```

#### Run chp-seg

From the superdataset root:

```bash
cd /data/proj_<study>
datalad containers-run -n pipeline/chp-seg \
  -m "chp-seg on sub-XXX ses-01" \
  -i BIDS/sub-XXX/ses-01/anat \
  -o derivatives/chp-seg \
  "--sequence_type T1 --name_pattern T1w.nii"
```

**NOTE:** `-i` must be the **folder that contains the images** (the `anat` folder), because that folder becomes `/data/in`.

**NOTE:** use `--name_pattern T1w.nii` and not just `T1w`, otherwise the `.json` sidecar and other files with `T1w` in their name (e.g. `_T1w_reorient.mat`) also match.

**NOTE:** on the very first run you will see `status(error): derivatives/chp-seg [File unknown to git]` before the command starts. This is harmless: datalad checks the output folder before it exists.

Output per image, in `derivatives/chp-seg/<sub_ses_image name>/`:

- `<sub_ses_image name>.nii.gz`: the N4 bias-corrected image in native space;
- `<sub_ses_image name>_chp_mask.nii.gz`: the choroid plexus segmentation;
- a pdf QA report.

### 4b. All subjects and sessions

```bash
cd /data/proj_<study>
out=derivatives/chp-seg
failed_log=$(mktemp)   # temporary log, see the IMPORTANT NOTE below
for anat in BIDS/sub-*/ses-*/anat; do
  sub=$(echo "$anat" | cut -d/ -f2)
  ses=$(echo "$anat" | cut -d/ -f3)
  # skip if there is no T1w image, or if this subject/session was already processed
  ls "$anat"/*T1w.nii* >/dev/null 2>&1 || { echo "no T1w for ${sub} ${ses}, skipping"; continue; }
  [ -d "${out}/${sub}_${ses}_T1w" ] && { echo "${sub}_${ses}_T1w exists, skipping"; continue; }
  datalad containers-run -n pipeline/chp-seg \
    -m "chp-seg on ${sub} ${ses}" \
    -i "$anat" \
    -o "$out" \
    "--sequence_type T1 --name_pattern T1w.nii" \
    || echo "chp-seg FAILED for ${sub} ${ses}" >> "$failed_log"
done
# after the loop: move the log into derivatives/chp-seg and save it
if [ -s "$failed_log" ]; then
  mv "$failed_log" "${out}/chp-seg_failed.txt"
  datalad save -m "chp-seg: log of failed subjects" "${out}/chp-seg_failed.txt"
else
  rm "$failed_log"
fi
```

**IMPORTANT NOTE:** do **not** write the failed log directly into the dataset during the loop. An unsaved file makes the dataset "dirty", and every following `containers-run` then stops with `run(impossible): ... clean dataset required`. That is why the loop writes to a temporary file first and only moves and saves it into `derivatives/chp-seg/chp-seg_failed.txt` after the loop has finished.

**NOTE:** the skip check assumes the output folder is named after the BIDS filename without extension (`sub-XXX_ses-XX_T1w`). If your T1w files have extra entities (e.g. `_acq-mprage_`), adapt the folder name in the `[ -d ... ]` line.

**TIPS:**

- start the loop in a `tmux` or `screen` session, or with `nohup`, since processing all subjects takes hours;
- for datasets without sessions, use `BIDS/sub-*/anat` and drop the `ses` level;
- each subject is a separate `datalad run` record, so you can rerun a single subject later with `datalad rerun <commit>`.

**IMPORTANT NOTE:** if a run fails, datalad does not save anything. Remove the partial output before you try again, otherwise the loop will skip that subject:

```bash
rm -rf derivatives/chp-seg/sub-XXX_ses-X_T1w
datalad status   # should show nothing for derivatives/chp-seg
```

## 5. Troubleshooting

These are all the errors we hit while setting up chp-seg, in the order we hit them, and what fixed each one.

| Error | Cause | Fix |
|---|---|---|
| `/bin/sh: 1: Syntax error: end of file unexpected` | the command string contained `<` or `>` (e.g. a placeholder like `<input/output flags>` copied literally), which the shell reads as redirection | remove placeholder text from the `containers-run` command |
| `No runscript found in container, executing /bin/sh` followed by `/bin/sh: 0: Illegal option --` | `singularity run` did not start the tool, so the tool's arguments went to `/bin/sh` | use `singularity exec` and start the tool explicitly ([2a](#2a-check-the-runscript-entrypoint)) |
| `run(impossible): ... clean dataset required` | the image or the `containers-add` change is not saved in `pipeline`, or the superdataset has not saved the new state of `pipeline` | `datalad save -m "..."` in `pipeline`, then in the superdataset root |
| `FATAL: stat /app/serial_process: no such file or directory` | typo in the chp_seg README | the entrypoint is `/app/serialize_process` ([2b](#2b-look-at-the-files-inside-the-image)) |
| `./serialize_process: line 4: import: command not found` | the script was started with `bash`, but it is a Python script | start it with the interpreter from its `#!` line ([2c](#2c-check-the-interpreter-of-the-entrypoint-script)) |
| `FATAL: stat /app/venv/bin/python: no such file or directory` | the `venv` in the image has no Python executable | use `/usr/bin/python3` |
| `sh: 1: N4BiasFieldCorrection: not found`, followed by a segfault, missing `ants0GenericAffine.mat` and `FileNotFoundError ... _mni152.nii.gz` | ANTs is not on the `PATH` inside the container. Every later error follows from N4 not producing its output | add `--env PATH=/opt/ANTs/bin:...` to the `call-fmt` ([2d](#2d-check-where-the-tools-dependencies-live-and-the-path)) |

**General recipe when a new Docker-only tool fails:**

1. `singularity inspect --runscript <image>.sif`: what is the entrypoint, and is it a relative path?
2. `singularity exec <image>.sif ls -la /app` (or wherever the entrypoint lives): does the file exist, and can you execute it?
3. `singularity exec <image>.sif head -3 <entrypoint>`: which interpreter does it need?
4. `singularity exec <image>.sif sh -c 'echo $PATH'`: are all the tools it calls on the `PATH`?
5. Read the README for fixed input/output folders, and bind those with `{{inputs[0]}}`/`{{outputs[0]}}`.
6. Test the tool once with a plain `singularity exec` command on a copy of one subject's data (`cp -L` to copy the real file instead of the symlink), and only then wrap it in `containers-run`.
