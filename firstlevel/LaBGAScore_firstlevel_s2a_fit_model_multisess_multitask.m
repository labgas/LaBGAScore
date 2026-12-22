%% LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m
%
%
% *USAGE*
%
% This is the multi-session/multi-task variant of
% LaBGAScore_firstlevel_s2_fit_model.m: same overall pipeline (fit and
% diagnose first level models), but branching on nr_sess (from
% LaBGAScore_firstlevel_s1a_options_dsgn_multisess_multitask.m) so that a
% design with more than one session (e.g. drug/placebo, or timepoints) is
% handled by an explicit `for ses = 1:nr_sess` loop nested inside the
% subject loop, in addition to the single-session code path shared with
% s2_fit_model.m. Within each subject/session, image, noise, and events
% file discovery is additionally filtered by `taskname` (one task per
% run of this script; see LaBGAScore_firstlevel_s1a_..._multitask.m's
% `tasknames`/`taskname` options) rather than assuming a single task.
% The subject loop follows s2_fit_model.m: it loops over `derivsubjs`,
% which is replaced by `LaBGAS_options.subjs2analyze` when that option is
% non-empty.
%
% Step by step, this script:
%
% 1. checks dependencies, cloning CANlab Github repos if not yet present,
%   and adding all necessary (sub)folders to Matlab path if needed
%
% 2. creates the first level directory structure
%   NOTE: if you are using datalad (LaBGAS default), create the firstlevel
%   directory (without subdirectories) first using datalad commands from
%   your Linux terminal
%
% 3. reorganizes derivdirs and their content for each subject (and, for
%   nr_sess > 1, each session), with run-specific subdirs
%
% 4. extracts noise regressors from fMRIprep output or creates them using
%   CANlab functions (option specified in previous script) and saves them in
%   the correct format to the run-specific directories for each subject
%   NOTE: by default we use the following noise regressors
%       a) global CSF signal
%       b) 12 head motion parameters: six directions and their
%          derivatives, z-scored; 24 with the quadratic terms of both if
%          LaBGAS_options.movement_reg_quadratic is true (default false
%          since 2026-12-22, see firstlevel/VALIDATION.md)
%           NOTE: for more info: https://canlab.github.io/_pages/tutorials/html/first_level_spm12.html
%       c) dummy spike regressors
%
% 5. extracts onsets, durations, and (if applicable) parametric modulators
%   from events.tsv files created by LaBGAScore_prep_s1_write_events.tsv, and
%   saves them in the correct format to the run-specific directories for each
%   subject
%
% 6. plots design (matrix) of conditions and their parametric modulators for each run, and
%   saves the output to model-specific subdir within run-specific subdirs in
%   derivdir
%
% 7. defines and estimates the first level model and saves the spm batches
%   NOTE: CANlab function called by this script in this step:
%       canlab_glm_subject_levels_old.m (firstlevel/functions/) - an
%       older CANlab version kept because the current
%       canlab_glm_subject_levels.m errors out on this repo's handling
%       of missing onset/duration files (see inline comment at the call
%       site)
%
% 8. runs diagnostics on the first level model and publishes the output as
%   an html report by calling the subsequent
%   LaBGAScore_firstlevel_s3_diagnose_model script
%   NOTE: CANlab function called by this script
%       https://github.com/canlab/CanlabCore/blob/master/CanlabCore/diagnostics/scn_spm_design_check.m
%   NOTE: published with LaBGAScore_prov_publish (clean/) rather than a bare
%       publish(), so every report carries a Provenance section recording the
%       commit of each dependency the run reached, with a .tsv/.mat copy under
%       <DSGN.modeldir>/provenance/<subject>/ - one snapshot per subject per
%       model. See clean/README_provenance.md
%
% LaBGAScore_firstlevel_s1a_options_dsgn_multisess_multitask.m should always
% be run prior to this script, which will check whether this is the case,
% and run it if not
% This script is generic, i.e. it should not need any study-specific
% modifcations in principle, except for changing the names of generic
% scripts into study-specific ones on
% - line 141-
% - line 1814-
%   NOTE: LaBGAScore first level scripts have been tested on Ubuntu 20.04.3
%           and Windows 10 (thanks to Anne Willems), NOT (yet) on Mac OS X
%
%
% *DEPENDENCIES*
%
% 1. spm12 on Matlab path, with /canonical, /config, /matlabbatch, and
%   /toolbox subdirectories
% 2. CANlabCore & CANlabPrivate Github repos cloned and on Matlab path
%   https://github.com/canlab/CanlabCore
%   https://github.com/canlab/CanlabPrivate 
%   NOTE: dependencies are checked and cloned/added by the script if needed
% 3. LaBGAScore Github repo on Matlab path WITH subfolders, for
%   clean/LaBGAScore_prov_publish (and the functions it calls) used in step 8
%   https://github.com/labgas/LaBGAScore
%
%
% *INPUTS*
%
% 1. BIDS compliant dataset organized according to LaBGAS convention,
%   preprocessed using fmriprep,
%   and smoothed using LaBGAScore_prep_s2_smooth or another method
% 2. DSGN structure & options defined in LaBGAScore_firstlevel_s1_options_dsgn_structure
% 3. confound_timeseries.tsv files generated by fmriprep 
%   (if LaBGAS_options.mandatory.spike_def option == 'fmriprep')
% 4. events.tsv files generated by LaBGAScore_prep_s1_write_events_tsv or another method
%
%
% *OUTPUTS*
%
% Run-specific in derivatives/fmriprep/sub-xxx/func, including 
% 1. plots illustrating design
% 2. files needed for running first level analysis using canlab/spm GLM batch tools
%
% First level directories for each subject for the model specified in DSGN, including
% 1. DSGN.mat file
% 2. SPM.mat file
% 3. beta_, con_, and spm_T images
% 4. SPM batches
%   a) specify and estimate model
%   b) specify contrasts
% 5. diagnostics subdirectory with html report
%
%
% -------------------------------------------------------------------------
%
% modified by: Lukas Van Oudenhove
%
% date:   March, 2022
%
% -------------------------------------------------------------------------
%
% LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m         v2.2
%
% last modified: 2026/09/02
%
%
%% MAKE SURE DEPENDENCIES ARE ON MATLAB PATH, AND PREVIOUS SCRIPT IS RUN

% check whether LaBGAScore_firstlevel_s1_options_dsgn_struct has been run
% STUDY-SPECIFIC: replace LaBGAScore with name of study-specific script in code below

if ~exist('DSGN','var')
    warning('\nDSGN structure variable not found in Matlab workspace, running LaBGAScore_firstlevel_s1a_options_dsgn_struct_multisess_multitask before proceeding')
    LaBGAScore_firstlevel_s1a_options_dsgn_multisess_multitask;
    cd(rootdir);
else
    cd(rootdir);
end

% check whether spm subdirs are on path, add if needed

spmcanonicaldir = fullfile(spmrootdir,'canonical');
    if sum(contains(matlabpath,spmcanonicaldir)) == 0
        addpath(spmcanonicaldir,'-end');
        warning('\nadding %s to end of Matlab path',spmcanonicaldir)
    end
spmconfigdir = fullfile(spmrootdir,'config');
    if sum(contains(matlabpath,spmconfigdir)) == 0
        addpath(spmconfigdir,'-end');
        warning('\nadding %s to end of Matlab path',spmconfigdir)
    end
spmmatlabbatchdir = fullfile(spmrootdir,'matlabbatch');
    if sum(contains(matlabpath,spmmatlabbatchdir)) == 0
        addpath(spmmatlabbatchdir,'-end');
        warning('\nadding %s to end of Matlab path',spmmatlabbatchdir)
    end
spmtoolboxdir = fullfile(spmrootdir,'toolbox');
    if sum(contains(matlabpath,spmtoolboxdir)) == 0
        addpath(spmtoolboxdir,'-end');
        warning('\nadding %s to end of Matlab path',spmtoolboxdir)
    end
    
% check whether CANlab Github repos are cloned and on Matlab path, clone and/or add if needed

  % CANLABCORE
    canlabcoredir = fullfile(githubrootdir,'CanlabCore');
        if ~isfolder(canlabcoredir) % canlabcore not yet cloned
          canlabcoreurl = "https://github.com/canlab/CanlabCore.git";
          canlabcoreclonecmd = ['git clone ' canlabcoreurl];
          cd(githubrootdir);
          [status,cmdout] = system(canlabcoreclonecmd);
          disp(cmdout);
              if status == -0
                  addpath(genpath(canlabcoredir,'-end'));
                  warning('\ngit succesfully cloned %s to %s and added repo to Matlab path',canlabcoreurl, canlabcoredir)
              else
                  error('\ncloning %s into %s failed, please try %s in linux terminal before proceeding, or use Gitkraken',canlabcoreurl,canlabcoredir,canlabcoreclonecmd)
              end
          cd(rootdir);
          clear status cmdout
        elseif ~exist('fmri_data.m','file') % canlabcore cloned but not yet on Matlab path
            addpath(genpath(canlabcoredir),'-end');
        end
        
  % CANLABPRIVATE
    canlabprivdir = fullfile(githubrootdir,'CanlabPrivate');
        if ~isfolder(canlabprivdir) % canlabprivate not yet cloned
          canlabprivurl = "https://github.com/canlab/CanlabPrivate.git";
          canlabprivclonecmd = ['git clone ' canlabprivurl];
          cd(githubrootdir);
          [status,cmdout] = system(canlabprivclonecmd);
          disp(cmdout);
              if status == -0
                  addpath(genpath(canlabprivdir,'-end'));
                  warning('\ngit succesfully cloned %s to %s and added repo to Matlab path',canlabprivurl, canlabprivdir)
              else
                  error('\ncloning %s into %s failed, please try %s in linux terminal before proceeding, or use Gitkraken',canlabprivurl,canlabprivdir,canlabprivclonecmd)
              end
          cd(rootdir);
          clear status cmdout
        elseif ~exist('power_calc.m','file') % canlabprivate cloned but not yet on Matlab path
            addpath(genpath(canlabprivdir),'-end');
        end

    
%% CREATE DIRECTORY STRUCTURE

% define mkdir as an anonymous function that can be applied to cell arrays
% to crease directory structure

sm=@(x)mkdir(x);

% create first level directory

firstleveldir = fullfile(rootdir,'firstlevel');
    if ~exist(firstleveldir,'dir')
        mkdir(firstleveldir);
    end

% create firstmodeldir

firstmodeldir = DSGN.modeldir;
    if ~exist(firstmodeldir,'dir')
        mkdir(firstmodeldir);
    end

% write subjectdirs in firstmodeldir

firstmodeldirlist = dir(firstmodeldir);
    if ~contains([firstmodeldirlist(:).name],'sub-') % checks whether there are already subject dirs in firstmodeldir
        cd (firstmodeldir);
        cellfun(sm,derivsubjs);
    end
    
cd(rootdir);

% create list of subjectdirs in firstmodel dir

firstlist = dir(fullfile(firstmodeldir,'sub-*'));
firstsubjs = cellstr(char(firstlist(:).name));

    for firstsub = 1:size(firstsubjs,1)
        firstsubjdirs{firstsub,1} = fullfile(firstlist(firstsub).folder,firstlist(firstsub).name);
    end


%% LOOP OVER SUBJECTS
%--------------------------------------------------------------------------

% restrict to user-selected subjects if requested, exactly as in
% LaBGAScore_firstlevel_s2_fit_model.m; derivsubjs then drives the loop, and
% all subject-level dirs below are built from the subject NAME rather than
% from an index into the full-length dir lists, so both cases stay aligned

if isfield(LaBGAS_options,'subjs2analyze')

    if ~isempty(LaBGAS_options.subjs2analyze)

        derivsubjs = LaBGAS_options.subjs2analyze';

    end

end

for sub = 1:size(derivsubjs,1)

    if nr_sess == 1 || ~exist('nr_sess','var')

        %% DEFINE SUBJECT LEVEL DIRS & FILENAMES
        subjderivdir = fullfile(derivdir, derivsubjs{sub}, 'func');
        subjBIDSdir = fullfile(BIDSdir, derivsubjs{sub}, 'func');
        subjfirstdir = fullfile(DSGN.modeldir, derivsubjs{sub});

        BIDSimgs = dir(fullfile(subjBIDSdir,['*' taskname '*bold.nii.gz']));
        BIDSimgs = {BIDSimgs(:).name}';
        BIDSidx = ~contains(BIDSimgs,'rest'); % omit resting state scan if it exists
        BIDSimgs = {BIDSimgs{BIDSidx}}';

        % look in the run-* subdirs first and fall back to the flat layout: once this
        % script has run, the smoothed images live in the run dirs, and after
        % LaBGAScore_clean_gzip_all_nii they are gzipped there rather than at the top
        % level, so globbing only the top level left the pipeline unable to re-run on
        % its own output
        derivimgs = dir(fullfile(subjderivdir,'run-*',['s6*' taskname '*.nii.gz']));
        if isempty(derivimgs)
            derivimgs = dir(fullfile(subjderivdir,['s6*' taskname '*.nii.gz']));
        end
        derivimgs = {derivimgs(:).name}';

        derividx = ~contains(derivimgs,'rest'); % omit resting state scan if it exists
        derivimgs = {derivimgs{derividx}}';

        fmriprep_noisefiles = dir(fullfile(subjderivdir,['*' taskname '*desc-confounds_timeseries.tsv']));
        fmriprep_noisefiles = {fmriprep_noisefiles(:).name}';
        noiseidx = ~contains(fmriprep_noisefiles,'rest'); % omit resting state scan if it exists
        fmriprep_noisefiles = {fmriprep_noisefiles{noiseidx}}';

        % keep only the runs that have BOTH a smoothed image and a confounds file,
        % matched on the run label. The two lists are globbed independently but consumed
        % POSITIONALLY below - derivimgs{run} is opened inside the run dir named from
        % fmriprep_noisefiles{run} - so an unmatched entry does not merely miscount, it
        % shifts every later run onto the wrong image, with no error. fMRIPrep does write
        % a confounds file for runs that were excluded upstream, so this does occur.
        runlab = @(c) regexp(c,'run-\\d+','match','once');
        img_runs   = cellfun(runlab, derivimgs, 'UniformOutput', false);
        noise_runs = cellfun(runlab, fmriprep_noisefiles, 'UniformOutput', false);
            if ~any(cellfun(@isempty, img_runs)) && ~any(cellfun(@isempty, noise_runs))
                keep_img   = ismember(img_runs, noise_runs);
                keep_noise = ismember(noise_runs, img_runs);
                    if ~all(keep_img) || ~all(keep_noise)
                        warning('\\n%s: dropping run(s) that lack either a smoothed image or a confounds file: %s', ...
                            derivsubjs{sub}, strjoin(unique([noise_runs(~keep_noise); img_runs(~keep_img)]),', '));
                    end
                derivimgs           = derivimgs(keep_img);
                fmriprep_noisefiles = fmriprep_noisefiles(keep_noise);
            end

            for runname = 1:size(fmriprep_noisefiles,1)
                subjrunnames{runname} = strsplit(fmriprep_noisefiles{runname},'_desc');
                subjrunnames{runname} = subjrunnames{runname}{1};
                if size(tasknames,1) == 1
                    subjrundirnames{runname} = subjrunnames{runname}(end-4:end);
                else
                    subjrundirnames{runname} = [subjrunnames{runname}(end-4:end) '_' taskname];
                end
            end

        subjrunnames = subjrunnames';
        subjrundirnames = subjrundirnames';

        % resolve the events.tsv that applies to each run by the BIDS inheritance
        % principle: a run-specific file next to the functional image wins, then a
        % session- or subject-level file, then one at the dataset root. A block design
        % with fixed timing is often stored once as <BIDSdir>/task-<label>_events.tsv
        % instead of being copied per subject and run, and both layouts are valid BIDS.
        % Resolution is shared with LaBGAScore_firstlevel_task_motion_diagnostics.
        eventsfiles = cell(size(fmriprep_noisefiles,1),1);
            for runname = 1:size(fmriprep_noisefiles,1)
                [eventsfiles{runname},eventshow] = LaBGAScore_firstlevel_find_events(BIDSdir,derivsubjs{sub},subjrunnames{runname});
                    if isempty(eventsfiles{runname})
                        error('\\nno events.tsv found for %s %s: looked for a run-specific file in %s, then for inherited files up to %s, please check before proceeding', ...
                            derivsubjs{sub},subjrundirnames{runname},subjBIDSdir,BIDSdir);
                    end
                fprintf('\\nevents for %s %s resolved by %s: %s\\n',derivsubjs{sub},subjrundirnames{runname},eventshow,eventsfiles{runname});
            end

        % create rundirs in subjderivdir if needed
            if ~isfolder(fullfile(subjderivdir,subjrundirnames{1}))
                cd(subjderivdir);
                cellfun(sm,subjrundirnames);
            end
    
        % sanity check #1: number of images & noise files
        % The model is fitted from the SMOOTHED DERIVATIVES and the fMRIPREP CONFOUNDS,
        % and those two drive the run loop, so a mismatch between them is fatal. The RAW
        % BIDS images are only read when spike_def = 'CANlab'; with spike_def = 'fMRIprep'
        % they never enter the model, so their absence - which happens when a study's raw
        % data does not live in this superdataset - is reported rather than treated as
        % fatal. Events are not counted here: under BIDS inheritance a single file can
        % serve many runs, so they are resolved per run above, where an unresolved run
        % already errors.
            if ~isequal(size(derivimgs,1),size(fmriprep_noisefiles,1))
                error('\\nnumbers of preprocessed images (%d) and noise files (%d) do not match for %s; these drive the run loop, please check derivimgs and fmriprep_noisefiles before proceeding', ...
                    size(derivimgs,1),size(fmriprep_noisefiles,1),derivsubjs{sub});
            elseif strcmpi(LaBGAS_options.mandatory.spike_def,'CANlab')==1 && ~isequal(size(BIDSimgs,1),size(derivimgs,1))
                error('\\nspike_def = CANlab reads the raw BIDS images, but %s has %d of them against %d preprocessed images, please check before proceeding', ...
                    derivsubjs{sub},size(BIDSimgs,1),size(derivimgs,1));
            elseif ~isequal(size(BIDSimgs,1),size(derivimgs,1))
                warning('\\n%s has %d raw BIDS images against %d preprocessed images and %d noise files; raw images are not used with spike_def = %s, continuing', ...
                    derivsubjs{sub},size(BIDSimgs,1),size(derivimgs,1),size(fmriprep_noisefiles,1),LaBGAS_options.mandatory.spike_def);
            else
                warning('\\nnumbers of raw images, preprocessed images, and noise files match for %s, continuing',derivsubjs{sub});
            end
    
        cd(rootdir);

        %% LOOP OVER RUNS: CREATE NOISE REGRESSORS, ONSETS, DURATIONS, AND PARAMETRIC MODULATORS
    
        for run = 1:size(fmriprep_noisefiles,1)

            %% PREP WORK

            % define subdir for this run
            rundir = fullfile(subjderivdir,subjrundirnames{run});

            % move fmriprep noisefile and smoothed image into subdir if needed
            % Match names EXACTLY, test the two files independently, and resolve the image
            % from wherever it actually is. The previous version tested contains() against
            % the concatenated directory listing, i.e. on substrings, so a file whose name
            % merely contains the wanted one made the guard conclude it was already staged;
            % it also used an elseif chain, so a run missing both files only got one; and it
            % tested for the .gz rather than the unzipped .nii it had just created, so every
            % re-run copied and gunzipped every image again.
            rundirlist  = dir(rundir);
            rundirfiles = {rundirlist(~[rundirlist(:).isdir]').name};
                if ~any(strcmp(rundirfiles,fmriprep_noisefiles{run}))
                    copyfile(fullfile(subjderivdir,fmriprep_noisefiles{run}),fullfile(rundir,fmriprep_noisefiles{run}));
                end
                if ~any(strcmp(rundirfiles,derivimgs{run}(1:end-3)))    % unzipped .nii not staged yet
                    if any(strcmp(rundirfiles,derivimgs{run}))          % .gz already in the run dir
                        gunzip(fullfile(rundir,derivimgs{run}));        % keep it: that is the dataset's copy
                    else                                                % flat layout, copy it in
                        copyfile(fullfile(subjderivdir,derivimgs{run}),fullfile(rundir,derivimgs{run}));
                        gunzip(fullfile(rundir,derivimgs{run}));
                        delete(fullfile(rundir,derivimgs{run}));
                    end
                end


            %% CONFOUND REGRESSOR FILES

            % load confound regressor file generated by fMRIprep into Matlab table
            % variable
            Rfull = readtable(fullfile(rundir,fmriprep_noisefiles{run}),'TreatAsEmpty','n/a','FileType', 'text', 'Delimiter', 'tab');

            % replace NaNs in first row with Os
            wh_replace = ismissing(Rfull(1,:));
                if any(wh_replace)
                    Rfull{1, wh_replace} = zeros(1, sum(wh_replace)); % make array of zeros of the right size
                end

            % calculate and extract confound regressors
                if strcmpi(LaBGAS_options.mandatory.spike_def,'fMRIprep')==1 % switch would probably make more sense in this case, but this works too!

                    % define regressors in fMRIprep output
                    regs=Rfull.Properties.VariableNames;
                    spike_cols = contains(regs,'motion_outlier');
                    Rspikes=Rfull(:,spike_cols);
                    Rspikes.spikes=sum(Rspikes{:,1:end},2);
                    volume_idx = [1:height(Rfull)]; 
                    spikes = volume_idx(Rspikes.spikes==1);

                    % flag user-specified number of volumes after each spike
                    % Motion can create artifacts lasting longer than the single image we
                    % usually account for using spike id scripts. we're also going to flag the
                    % following TRs, the number of which is defined by the user. If
                    % 'LaBGAS_options.spikes.spike_additional_vols' remains unspecified, everything will proceed as
                    % it did before, meaning spikes will be identified and flagged in the
                    % creation of nuisance regressors without considering the following TRs
                    % Add them if user requested, for both nuisance_covs and dvars_spikes_regs
                        if LaBGAS_options.spikes.spike_additional_vols ~= 0
                            additional_spikes_regs = zeros(height(Rfull),size(spikes,2)*LaBGAS_options.spikes.spike_additional_vols);
                                % This loop will create a separate column with ones in each row (TR) 
                                % we would like to consider a nuisance regressor
                                for spike = 1:size(spikes,2) 
                                    additional_spikes_regs(spikes(spike)+1 : spikes(spike)+LaBGAS_options.spikes.spike_additional_vols,(spike*LaBGAS_options.spikes.spike_additional_vols-(LaBGAS_options.spikes.spike_additional_vols-1)):(spike*LaBGAS_options.spikes.spike_additional_vols)) = eye(LaBGAS_options.spikes.spike_additional_vols);
                                end
                                clear spike
                            % if any spikes went beyond the end, trim it down
                            additional_spikes_regs = additional_spikes_regs(1:height(Rfull),:);
                            % add the additional spikes to the larger matrix
                            Rfull = [Rfull array2table(additional_spikes_regs)];
                        end

                    % remove redundant spike regressors
                    regs = Rfull.Properties.VariableNames;
                    spike_cols = contains(regs,'motion_outlier');
                    additional_spike_cols = contains(regs,'additional_spikes'); 
                    [duplicate_rows, ~] = find(sum(Rfull{:, spike_cols | additional_spike_cols}, 2)>1);
                        for row = 1:length(duplicate_rows) % This loop sets duplicate values to zero; drops them later (to keep indices the same during the loop)
                            [~,curr_cols] = find(Rfull{duplicate_rows(row),:}==1);
                            Rfull{duplicate_rows(row), curr_cols(2:end)} = 0;
                        end
                        clear row
                    Rfull = Rfull(1:height(Rfull), any(table2array(Rfull)));

                elseif strcmpi(LaBGAS_options.mandatory.spike_def,'CANlab')==1

                    % unzip & define raw image file
                    gunzip(fullfile(subjBIDSdir,BIDSimgs{run})); % raw images are needed when LaBGAS_options.mandatory.spike_def = CANlab, which calls a function that is incompatible with .nii.gz, hence we unzip
                    uBIDSimg = dir(fullfile(subjBIDSdir,'*bold.nii'));
                    uBIDSimg = fullfile(uBIDSimg(:).folder,uBIDSimg(:).name);

                    % add in canlab spike detection (Mahalanobis distance)
                    cd(rundir);
                    [~, mahal_spikes, ~, mahal_spikes_regs, ~] = scn_session_spike_id(uBIDSimg, 'doplot', 0); % CANlab function needs to be on your Matlab path
                    delete('*.img'); % delete implicit mask .hdr/.img files generated by the CANlab function on the line above, since we don't need/use them
                    delete('*.hdr');
                    delete('qc_results.yaml');
                    delete(uBIDSimg); % delete unzipped image since we don't need it anymore and it eats up space
                    mahal_spikes_regs(:,1) = []; %drop gtrim which is the global signal
                    Rfull(:,contains(Rfull.Properties.VariableNames,'motion_outlier'))=[]; % drop fmriprep motion outliers since we do not use them when LaBGAS_options.mandatory.spike_def = CANlab, and they cause redundancies
                    Rfull = [Rfull array2table(mahal_spikes_regs)];
                    cd(rootdir);

                    % add in dvars spike regressors that are non-redundant with mahal spikes
                    dvarsZ = [0; zscore(Rfull.dvars(2:end))]; % first element of dvars always = 0, drop it from zscoring and set it to Z=0
                    dvars_spikes = find(dvarsZ > LaBGAS_options.spikes.dvars_threshold);
                    same = ismember(dvars_spikes,mahal_spikes);
                    dvars_spikes(same) = []; % drop the redundant ones
                    dvars_spikes_regs = zeros(height(Rfull),size(dvars_spikes,1));
                        for dvar=1:size(dvars_spikes,1)
                            dvars_spikes_regs(dvars_spikes(dvar),dvar) = 1;
                        end
                    Rfull = [Rfull array2table(dvars_spikes_regs)];

                    % flag user-specified number of volumes after each spike
                    % Motion can create artifacts lasting longer than the single image we
                    % usually account for using spike id scripts. we're also going to flag the
                    % following TRs, the number of which is defined by the user. If
                    % 'LaBGAS_options.spikes.spike_additional_vols' remains unspecified, everything will proceed as
                    % it did before, meaning spikes will be identified and flagged in the
                    % creation of nuisance regressors without considering the following TRs
                    % Add them if user requested, for both nuisance_covs and dvars_spikes_regs
                        if LaBGAS_options.spikes.spike_additional_vols ~= 0
                            % concatenate generated spike and DVARS regs. We
                            % would like to flag subsequent TR's with respect to both of these
                            % measures.
                            spikes = [mahal_spikes;dvars_spikes];
                            additional_spikes_regs = zeros(size(mahal_spikes_regs,1),size(spikes,1)*LaBGAS_options.spikes.spike_additional_vols);
                                % This loop will create a separate column with ones in each row (TR) 
                                % we would like to consider a nuisance regressor
                                % Performs this function for spikes and DVARS. 
                                for spike = 1:size(spikes,1) 
                                    additional_spikes_regs(spikes(spike)+1 : spikes(spike)+spike_additional_vols,(spike*spike_additional_vols-(spike_additional_vols-1)):(spike*spike_additional_vols)) = eye(spike_additional_vols);
                                end
                                clear spike
                            % if any spikes went beyond the end, trim it down
                            additional_spikes_regs = additional_spikes_regs(1:height(Rfull),:);
                            % add the additional spikes to the larger matrix
                            Rfull = [Rfull array2table(additional_spikes_regs)];
                        end

                    % remove redundant spike regressors
                    regs = Rfull.Properties.VariableNames;
                    spike_cols = contains(regs,'mahal_spikes'); 
                    dvars_cols = contains(regs,'dvars_spikes'); 
                    additional_spike_cols = contains(regs,'additional_spikes'); 

                    [duplicate_rows, ~] = find(sum(Rfull{:, spike_cols | dvars_cols | additional_spike_cols}, 2)>1);
                    % set duplicate values to zero; drops them later (to keep indices the same during the loop)
                        for row = 1:size(duplicate_rows,1) 
                            [~,curr_cols] = find(Rfull{duplicate_rows(row),:}==1);
                            Rfull{duplicate_rows(row), curr_cols(2:end)} = 0;
                        end
                        clear row
                    Rfull = Rfull(1:size(mahal_spikes_regs,1), any(table2array(Rfull)));
                else
                    error('\ninvalid LaBGAS_options.mandatory.spike_def option %s specified in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct.m, please check before proceeding', LaBGAS_options.mandatory.spike_def)
                end

            % Select confound and spike regressors to return for use in GLM 
            regsfull = Rfull.Properties.VariableNames;
            motion_cols = contains(regsfull,'rot') | contains(regsfull,'trans');
            motion_cols_no_quad = (contains(regsfull,'rot') | contains(regsfull,'trans')) & ~contains(regsfull,'power2');
            spike_cols = contains(regsfull,'mahal_spikes') | contains(regsfull,'motion_outlier'); 
            dvars_cols = contains(regsfull,'dvars_spikes'); 
            additional_spike_cols = contains(regsfull,'additional_spikes'); 
                if LaBGAS_options.movement_reg_quadratic
                    Rmotion = Rfull(:,motion_cols);
                else
                    Rmotion = Rfull(:,motion_cols_no_quad);
                end
            Rspikes = Rfull(:,spike_cols | dvars_cols | additional_spike_cols);
            Rcsf = table(Rfull.csf,'VariableNames',{'csf'});

            % recalculate derivatives, z-score, and recalculate
            % quadratics to orthogonalize
            regsmotion = Rmotion.Properties.VariableNames;
            regsnot2keep = contains(regsmotion,'derivative') | contains(regsmotion,'power');
            regsderiv = regsmotion(~contains(regsmotion,'power'));
            regsderiv = regsderiv(contains(regsderiv,'derivative'));
            Rmotion = Rmotion(:,~regsnot2keep);
            deriv = @(x) gradient(x);
            Rmotionderiv = varfun(deriv,Rmotion);
                for regderiv = 1:size(Rmotionderiv.Properties.VariableNames,2)
                    Rmotionderiv.Properties.VariableNames{regderiv} = regsderiv{regderiv};
                end
            Rmotionderiv = [Rmotion,Rmotionderiv];
            regsmotion2 = Rmotionderiv.Properties.VariableNames;
            zscore = @(x) zscore(x);
            Rmotionzscore = varfun(zscore,Rmotionderiv);
                for regz = 1:size(Rmotionzscore.Properties.VariableNames,2)
                    Rmotionzscore.Properties.VariableNames{regz} = regsmotion2{regz};
                end

                if LaBGAS_options.movement_reg_quadratic
                    quad = @(x) x.^ 2;
                    Rmotionquad = varfun(quad,Rmotionzscore);
                    Rmotionfinal = [Rmotionzscore,Rmotionquad];
                else Rmotionfinal = Rmotionzscore;
                end
            R = [Rmotionfinal,Rspikes,Rcsf];

            % get row indices for spikes for later use
            Rspikes.spikes=sum(Rspikes{:,1:end},2);
            volume_idx = [1:height(Rfull)]; 
            spikes = volume_idx(Rspikes.spikes==1)';

            % compute and output how many spikes total
            n_spike_regs = sum(dvars_cols | spike_cols | additional_spike_cols);
            n_spike_regs_percent = n_spike_regs / height(Rfull);

            % print warning if #volumes identified as spikes exceeds
            % user-defined threshold
                if n_spike_regs_percent > LaBGAS_options.mandatory.spikes_percent_threshold
                    warning('\nnumber of volumes identified as spikes exceeds threshold %1.2f in %s',LaBGAS_options.mandatory.spikes_percent_threshold,subjrunnames{run})
                end

            % save confound regressors as matrix named R for use in
            % SPM/CANlab GLM model tools
            R=table2array(R);

            % define and create subdir for model
            runmodeldir = fullfile(rundir,DSGN.modelingfilesdir);
                if ~exist(runmodeldir,'dir')
                    mkdir(runmodeldir);
                end

            % write confound regressors
            filename_noise_regs = fullfile(runmodeldir,DSGN.multireg);
            save(filename_noise_regs,'R');

            clear Rmotion* Rcsf Rspikes

            %% EVENTS FILES

            % read events.tsv files
            O = readtable(eventsfiles{run},'FileType', 'text', 'Delimiter', 'tab');
            O.trial_type = categorical(O.trial_type);

            % sanity check #2: conditions
            cat_conds = reordercats(categorical(DSGN.conditions{run}));
            cat_conds = categories(cat_conds);
            cat_trial_type = cellstr(unique(O.trial_type));

                if sum(contains(cat_conds,cat_trial_type)) ~= size(cat_conds,1)
                    error('\nconditions in %s include conditions in DSGN structure, please check before proceeding',fmriprep_noisefiles{run})
                else 
                    warning('\nconditions in %s include conditions in DSGN structure, continuing',fmriprep_noisefiles{run})
                end

            % omit trials that coincide with spikes if that option is chosen
                if strcmpi(LaBGAS_options.mandatory.omit_spike_trials,'yes')==1
                    same=ismember(O.onset,spikes); % identify trials for which onset coincides with spike
                    O(same,:)=[]; % get rid of trials coinciding with spikes
                elseif strcmpi(LaBGAS_options.mandatory.omit_spike_trials,'no')==1
                else
                    error('\ninvalid LaBGAS_options.mandatory.omit_spike_trials option %s set in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct.m',LaBGAS_options.mandatory.omit_spike_trials)
                end

            % initialize structures for conditions
                for cond = 1:size(DSGN.conditions{1},2)
                    cond_struct{cond} = struct('name',{DSGN.conditions{run}(cond)}, ...
                        'onset',{{[]}}, ...
                        'duration',{{[]}});
                end

                clear cond

            % fill structures with onsets and durations
                for trial = 1:size(O.trial_type,1)
                    cond = 1;
                    while cond < size(DSGN.conditions{run},2) + 1
                        if contains(DSGN.conditions{run}{cond},char(O.trial_type(trial)))
                                cond_struct{cond}.onset{1} = [cond_struct{cond}.onset{1},O.onset(trial)];
                                cond_struct{cond}.duration{1} = [cond_struct{cond}.duration{1},O.duration(trial)];
                        end
                    cond = cond + 1;
                    end
                    continue
                end

                clear trial cond

            % create and plot design including conditions of no interest, and
            % save figure

            if LaBGAS_options.display.plotdesign

                nii = dir(fullfile(rundir,'*.nii')).name;
                nii_hdr = read_hdr(fullfile(rundir,nii)); % reads Nifti header of smoothed image into a structure

                    if isfield(DSGN,'convolution')
                        switch DSGN.convolution.type
                            case 'hrf'
                                if DSGN.convolution.time == 0
                                    hrf_name = spm_hrf(1);
                                elseif DSGN.convolution.time == 1
                                    if DSGN.convolution.dispersion == 0
                                        hrf_name = 'hrf (with time derivative)';
                                    elseif DSGN.convolution.dispersion == 1
                                        hrf_name = 'hrf (with time and dispersion derivatives)';
                                    else
                                        error('\nUnrecognized convolution type: %s',DSGN.convolution.dispersion)
                                    end
                                else
                                   error('\nUnrecognized convolution type: %s',DSGN.convolution.type)
                                end
                            case 'fir'
                                hrf_name = 'Finite Impulse Response';
                            otherwise
                                error('\nUnrecognized convolution type: %s',DSGN.convolution.type)
                        end
                    else
                        hrf_name = spm_hrf(1);
                    end                                

                ons_durs = cell(1,size(cat_conds,1));

                    for cond = 1:size(DSGN.conditions{run},2)
                        ons_durs{cond}(:,1) = cond_struct{1,cond}.onset{1};
                        ons_durs{cond}(:,2) = cond_struct{1,cond}.duration{1};
                    end

                    clear cond

                [Xfull,~,~,hrf_full] = onsets2fmridesign(ons_durs,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name);    

                f1 = figure;

                subplot(2,1,1);
                plotDesign(ons_durs,[],DSGN.tr,'samefig','basisset',hrf_name);
                ax1 = gca;
                ax1.TickLabelInterpreter = 'none';
                ax1.YTick = [1:size(DSGN.conditions{run},2)];
                ax1.YTickLabel = (DSGN.conditions{run});
                ax1.YLabel.String = 'condition';
                ax1.YLabel.FontSize = 12;
                ax1.YLabel.FontWeight = 'bold';
                ax1.XLabel.FontSize = 12;
                ax1.XLabel.FontWeight = 'bold';
                ax1.FontSize = 11;
                ax1.Title.FontSize = 14;
                ax1.Title.FontWeight = 'bold';
                ax1.TitleHorizontalAlignment = 'left';

                subplot(2,1,2);
                imagesc(zscore(Xfull(:,1:end-1)));
                colorbar
                ax2 = gca;
                ax2.TickLabelInterpreter = 'none';
                ax2.XTick = [1:size(DSGN.conditions{run},2)];
                ax2.XTickLabel = (DSGN.conditions{run});
                ax2.XTickLabelRotation = 45;
                ax2.XLabel.String = 'condition';
                ax2.XLabel.FontSize = 12;
                ax2.XLabel.FontWeight = 'bold';
                ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                ax2.YLabel.FontSize = 12;
                ax2.YLabel.FontWeight = 'bold';
                ax2.FontSize = 11;
                ax2.Title.FontSize = 14;
                ax2.Title.String = 'Design matrix';
                ax2.Title.FontWeight = 'bold';
                ax2.TitleHorizontalAlignment = 'left';

                sgtitle([derivsubjs{sub},' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');

                % size the canvas explicitly rather than relying on 'maximized', which is a
                % no-op without a window manager: headless the figure stays at MATLAB's
                % default 560x420 and the design panels come out cramped, with point-based
                % fonts rendering relatively too large. Called here, after all plotting, as
                % plugin_set_figure_size requires.
                plugin_set_figure_size('fig', f1);

                print(f1,fullfile(runmodeldir,['design_',derivsubjs{sub},'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                clear f1 ax1 ax2

            end % if loop plotdesign option


            %% PARAMETRIC MODULATORS IF SPECIFIED

            % prep work for parametric modulators
            if isfield(DSGN,'pmods')
                O.Properties.VariableNames(categorical(O.Properties.VariableNames) == LaBGAS_options.pmods.pmod_name) = {'pmod'};

                mean_pmod_run = mean(O.pmod,'omitnan'); % this demeans pmods per run rather than condition (as spm does), which may be useful in some cases, see https://www.researchgate.net/post/How_to_define_parametric_modulators_for_multiple_conditions_in_SPM
                    for trial = 1:height(O)
                        if ~isnan(O.pmod(trial))
                            O.pmod_demean_run(trial) = O.pmod(trial) - mean_pmod_run;
                        else
                            O.pmod_demean_run(trial) = O.pmod(trial);
                        end
                    end

                    clear trial

                    for cond = 1:size(DSGN.pmods{run},2)
                        
                        for trial = 1:height(O)
                            idx_cond(trial,1) = contains(DSGN.conditions{run}{cond},char(O.trial_type(trial)));
                        end
                        
                        mean_pmod_cond{cond} = mean(O.pmod(idx_cond)); % this demeans pmods per condition, as spm does; changed from original script to allow different condition names in different runs, to be tested
                        
                        clear idx_cond
                        
                        for trial = 1:height(O)
                            if ~isnan(O.pmod(trial))
                                if contains(DSGN.conditions{run}{cond},char(O.trial_type(trial))) % changed from original script to allow different condition names in different runs, to be tested
                                    O.pmod_demean_cond(trial) = O.pmod(trial) - mean_pmod_cond{cond};
                                else
                                    continue
                                end
                            else
                                O.pmod_demean_cond(trial) = O.pmod(trial);
                            end
                        end
                        
                        clear trial
                        
                    end

                    clear cond

            % add pmods to structures for conditions of interest
                    for pmod = 1:size(DSGN.pmods{run},2)
                        cond_struct{pmod}.pmod = struct('name',{DSGN.pmods{run}(pmod)}, ...
                            'param',{{[]}}, ...
                            'poly',{{LaBGAS_options.pmods.pmod_polynom}});
                        pmod_demean_run_struct{pmod}.pmod = struct('name',{strcat(DSGN.pmods{run}(pmod),'_demeaned_run')}, ...
                            'param',{{[]}}, ...
                            'poly',{{LaBGAS_options.pmods.pmod_polynom}}); % structure for demeaned pmods per run
                        pmod_demean_cond_struct{pmod}.pmod = struct('name',{strcat(DSGN.pmods{run}(pmod),'_demeaned_cond')}, ...
                            'param',{{[]}}, ...
                            'poly',{{LaBGAS_options.pmods.pmod_polynom}}); % structure for demeaned pmods per condition
                            if LaBGAS_options.pmods.pmod_ortho_off
                                cond_struct{pmod}.orth = {[0]};
                            end
                    end

                    clear pmod

                    for trial = 1:size(O.trial_type,1)
                        pmod = 1;
                        while pmod < size(DSGN.pmods{run},2) + 1
                            if contains(DSGN.conditions{run}{pmod},char(O.trial_type(trial))) % changed from original script to allow different condition names in different runs, to be tested
                                   cond_struct{pmod}.pmod.param{1} = [cond_struct{pmod}.pmod.param{1},O.pmod(trial)];
                                   pmod_demean_run_struct{pmod}.pmod.param{1} = [pmod_demean_run_struct{pmod}.pmod.param{1},O.pmod_demean_run(trial)];
                                   pmod_demean_cond_struct{pmod}.pmod.param{1} = [pmod_demean_cond_struct{pmod}.pmod.param{1},O.pmod_demean_cond(trial)];
                                   if LaBGAS_options.pmods.pmod_ortho_off
                                       cond_struct{pmod}.orth = {[0]};
                                   end
                            end
                        pmod = pmod + 1;
                        end
                        continue
                    end

                    clear pmod trial

                % get design matrix and plot

                if LaBGAS_options.display.plotdesign

                    ons_durs_int = cell(1,size(DSGN.pmods{run},2));
                    pmods_raw = cell(1,size(DSGN.pmods{run},2));
                    pmods_demean_run = cell(1,size(DSGN.pmods{run},2));
                    pmods_demean_cond = cell(1,size(DSGN.pmods{run},2));
                        for cond = 1:size(DSGN.pmods{run},2)
                                ons_durs_int{cond}(:,1) = cond_struct{cond}.onset{1};
                                ons_durs_int{cond}(:,2) = cond_struct{cond}.duration{1};
                                pmods_raw{cond}(:,1) = cond_struct{cond}.pmod.param{1};
                                pmods_demean_run{cond}(:,1) = pmod_demean_run_struct{cond}.pmod.param{1};
                                pmods_demean_cond{cond}(:,1) = pmod_demean_cond_struct{cond}.pmod.param{1};
                        end

                        clear cond

                        switch LaBGAS_options.pmods.pmod_type
                            case 'parametric_singleregressor'
                                [X_pmod_raw,~,~,hrf_pmod_raw] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name,'parametric_singleregressor',pmods_raw);

                                f2 = figure;

                                colors = get(gcf, 'DefaultAxesColorOrder');
                                colors = mat2cell(colors, ones(size(colors, 1), 1), 3);

                                subplot(2,1,1);
                                plot_matrix_cols(zscore(X_pmod_raw(:,1:end-1)),'horizontal',[],colors,3,[0 nii_hdr.tdim]);
                                ax1 = gca;
                                ax1.TickLabelInterpreter = 'none';
                                ax1.YTick = [1:size(DSGN.pmods{run},2)];
                                ax1.YTickLabel = DSGN.pmods{run};
                                ax1.YLabel.String = 'condition';
                                ax1.YLabel.FontSize = 12;
                                ax1.YLabel.FontWeight = 'bold';
                                ax1.XLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                ax1.XLabel.FontSize = 12;
                                ax1.XLabel.FontWeight = 'bold';
                                ax1.XLim = [0 (nii_hdr.tdim + 2)];
                                ax1.FontSize = 11;
                                ax1.Title.String = 'Predicted activity';
                                ax1.Title.FontSize = 14;
                                ax1.Title.FontWeight = 'bold';
                                ax1.TitleHorizontalAlignment = 'left';

                                subplot(2,1,2);
                                imagesc(zscore(X_pmod_raw(:,1:end-1)));
                                colorbar
                                ax2 = gca;
                                ax2.TickLabelInterpreter = 'none';
                                ax2.XTick = [1:size(DSGN.pmods{run},2)];
                                ax2.XTickLabel = (DSGN.pmods{run});
                                ax2.XTickLabelRotation = 45;
                                ax2.XLabel.String = 'condition';
                                ax2.XLabel.FontSize = 12;
                                ax2.XLabel.FontWeight = 'bold';
                                ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                ax2.YLabel.FontSize = 12;
                                ax2.YLabel.FontWeight = 'bold';
                                ax2.FontSize = 11;
                                ax2.Title.FontSize = 14;
                                ax2.Title.String = 'Design matrix';
                                ax2.Title.FontWeight = 'bold';
                                ax2.TitleHorizontalAlignment = 'left';

                                sgtitle([derivsubjs{sub},' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');

                                % size the canvas explicitly rather than relying on 'maximized', which is a
                                % no-op without a window manager: headless the figure stays at MATLAB's
                                % default 560x420 and the design panels come out cramped, with point-based
                                % fonts rendering relatively too large. Called here, after all plotting, as
                                % plugin_set_figure_size requires.
                                plugin_set_figure_size('fig', f2);

                                print(f2,fullfile(runmodeldir,['design_',LaBGAS_options.pmods.pmod_type,'_',derivsubjs{sub},'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                                clear f2 ax1 ax2

                            case 'parametric_standard'
                                [X_unmod,delta_unmod,delta_hires_unmod,hrf_unmod] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name);  
                                [X_pmod_run,delta,delta_hires,hrf_pmod] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name,'parametric_singleregressor',pmods_demean_cond); % unclear what to add as first column in matrix following 'parametric_standard' option

                                f2 = figure;

                                colors = get(gcf, 'DefaultAxesColorOrder');
                                colors = mat2cell(colors, ones(size(colors, 1), 1), 3);

                                subplot(2,2,[1 2]);
                                l1 = plot_matrix_cols(zscore(X_unmod(:,1:end-1)),'horizontal',[],colors,3,[0 nii_hdr.tdim]);
                                ax1 = gca;
                                ax1.TickLabelInterpreter = 'none';
                                ax1.YTick = [1:size(DSGN.pmods{run},2)];
                                ax1.YTickLabel = DSGN.conditions{run}(1:size(DSGN.pmods{run},2));
                                ax1.YLabel.String = 'condition';
                                ax1.YLabel.FontSize = 12;
                                ax1.YLabel.FontWeight = 'bold';
                                ax1.XLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                ax1.XLabel.FontSize = 12;
                                ax1.XLabel.FontWeight = 'bold';
                                ax1.XLim = [0 (nii_hdr.tdim + 2)];
                                ax1.FontSize = 11;
                                ax1.Title.String = 'Predicted activity';
                                ax1.Title.FontSize = 14;
                                ax1.Title.FontWeight = 'bold';
                                ax1.TitleHorizontalAlignment = 'left';

                                hold on

                                l2 = plot_matrix_cols(zscore(X_pmod_run(:,1:end-1)),'horizontal',[],colors,1.5,[0 nii_hdr.tdim]);
                                 for line = 1:size(l2,2)
                                     l2(line).LineStyle = '--';
                                 end

                                hold off

                                subplot(2,2,3);
                                imagesc(zscore(X_unmod(:,1:end-1)));
                                colorbar
                                ax2 = gca;
                                ax2.TickLabelInterpreter = 'none';
                                ax2.XTick = [1:size(DSGN.pmods{run},2)];
                                ax2.XTickLabel = DSGN.conditions{run}(1:size(DSGN.pmods{run},2));
                                ax2.XTickLabelRotation = 45;
                                ax2.XLabel.String = 'condition';
                                ax2.XLabel.FontSize = 12;
                                ax2.XLabel.FontWeight = 'bold';
                                ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                ax2.YLabel.FontSize = 12;
                                ax2.YLabel.FontWeight = 'bold';
                                ax2.FontSize = 11;
                                ax2.Title.FontSize = 14;
                                ax2.Title.String = 'Design matrix unmodulated';
                                ax2.Title.FontWeight = 'bold';
                                ax2.TitleHorizontalAlignment = 'left';

                                subplot(2,2,4);
                                imagesc(zscore(X_pmod_run(:,1:end-1)));
                                colorbar
                                ax3 = gca;
                                ax3.TickLabelInterpreter = 'none';
                                ax3.XTick = [1:size(DSGN.pmods{run},2)];
                                ax3.XTickLabel = DSGN.pmods{run};
                                ax3.XTickLabelRotation = 45;
                                ax3.XLabel.String = 'condition';
                                ax3.XLabel.FontSize = 12;
                                ax3.XLabel.FontWeight = 'bold';
                                ax3.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                ax3.YLabel.FontSize = 12;
                                ax3.YLabel.FontWeight = 'bold';
                                ax3.FontSize = 11;
                                ax3.Title.FontSize = 14;
                                ax3.Title.String = 'Design matrix modulated';
                                ax3.Title.FontWeight = 'bold';
                                ax3.TitleHorizontalAlignment = 'left';

                                sgtitle([derivsubjs{sub},' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');

                                % size the canvas explicitly rather than relying on 'maximized', which is a
                                % no-op without a window manager: headless the figure stays at MATLAB's
                                % default 560x420 and the design panels come out cramped, with point-based
                                % fonts rendering relatively too large. Called here, after all plotting, as
                                % plugin_set_figure_size requires.
                                plugin_set_figure_size('fig', f2);

                                print(f2,fullfile(runmodeldir,['design_',LaBGAS_options.pmods.pmod_type,'_',derivsubjs{sub},'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                                clear f2 ax1 ax2 ax3 l1 l2

                            otherwise
                                error('\nInvalid LaBGAS_options.pmods.pmod_type option %s specified in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct, please check before proceeding',LaBGAS_options.pmods.pmod_type)

                        end % switch pmod_type

                end % if loop plotdesign

            end % if loop pmods


            %% SAVE DESIGN FILES

            for cond = 1:size(DSGN.conditions{1},2)
                struct = cond_struct{cond};
                save(fullfile(runmodeldir,char(cond_struct{cond}.name)),'-struct','struct');
                clear struct
            end

            clear cond


        end % for loop over runs if nr_sess = 1
    
    
    else % nr_sess > 1
        
        %% LOOP OVER SESSIONS
        
        for ses = 1:nr_sess
            
            %% DEFINE SUBJECT LEVEL DIRS & FILENAMES

            subjderivdir = fullfile(derivdir, derivsubjs{sub},['ses-0' num2str(ses)],'func');
            subjBIDSdir = fullfile(BIDSdir, derivsubjs{sub},['ses-0' num2str(ses)],'func');
            subjfirstdir = fullfile(DSGN.modeldir, derivsubjs{sub});

            BIDSimgs = dir(fullfile(subjBIDSdir,['*' taskname '*bold.nii.gz']));
            BIDSimgs = {BIDSimgs(:).name}';
            BIDSidx = ~contains(BIDSimgs,'rest'); % omit resting state scan if it exists
            BIDSimgs = {BIDSimgs{BIDSidx}}';

            % look in the run-* subdirs first and fall back to the flat layout (see the
            % single-session branch above for why)
            derivimgs = dir(fullfile(subjderivdir,'run-*',['s6*' taskname '*.nii.gz']));
            if isempty(derivimgs)
                derivimgs = dir(fullfile(subjderivdir,['s6*' taskname '*.nii.gz']));
            end
            derivimgs = {derivimgs(:).name}';
            derividx = ~contains(derivimgs,'rest'); % omit resting state scan if it exists
            derivimgs = {derivimgs{derividx}}';

            fmriprep_noisefiles = dir(fullfile(subjderivdir,['*' taskname '*desc-confounds_timeseries.tsv']));
            fmriprep_noisefiles = {fmriprep_noisefiles(:).name}';
            noiseidx = ~contains(fmriprep_noisefiles,'rest'); % omit resting state scan if it exists
            fmriprep_noisefiles = {fmriprep_noisefiles{noiseidx}}';

            % keep only the runs that have BOTH a smoothed image and a confounds file,
            % matched on the run label. The two lists are globbed independently but consumed
            % POSITIONALLY below - derivimgs{run} is opened inside the run dir named from
            % fmriprep_noisefiles{run} - so an unmatched entry does not merely miscount, it
            % shifts every later run onto the wrong image, with no error. fMRIPrep does write
            % a confounds file for runs that were excluded upstream, so this does occur.
            runlab = @(c) regexp(c,'run-\\d+','match','once');
            img_runs   = cellfun(runlab, derivimgs, 'UniformOutput', false);
            noise_runs = cellfun(runlab, fmriprep_noisefiles, 'UniformOutput', false);
                if ~any(cellfun(@isempty, img_runs)) && ~any(cellfun(@isempty, noise_runs))
                    keep_img   = ismember(img_runs, noise_runs);
                    keep_noise = ismember(noise_runs, img_runs);
                        if ~all(keep_img) || ~all(keep_noise)
                            warning('\\n%s: dropping run(s) that lack either a smoothed image or a confounds file: %s', ...
                                derivsubjs{sub}, strjoin(unique([noise_runs(~keep_noise); img_runs(~keep_img)]),', '));
                        end
                    derivimgs           = derivimgs(keep_img);
                    fmriprep_noisefiles = fmriprep_noisefiles(keep_noise);
                end

                for runname = 1:size(fmriprep_noisefiles,1)
                    subjrunnames{runname} = strsplit(fmriprep_noisefiles{runname},'_desc');
                    subjrunnames{runname} = subjrunnames{runname}{1};
                    if size(tasknames,1) == 1
                        subjrundirnames{runname} = subjrunnames{runname}(end-4:end);
                    else
                        subjrundirnames{runname} = [subjrunnames{runname}(end-4:end) '_' taskname];
                    end
                end

            subjrunnames = subjrunnames';
            subjrundirnames = subjrundirnames';

            % resolve the events.tsv that applies to each run by the BIDS inheritance
            % principle: a run-specific file next to the functional image wins, then a
            % session- or subject-level file, then one at the dataset root. A block design
            % with fixed timing is often stored once as <BIDSdir>/task-<label>_events.tsv
            % instead of being copied per subject and run, and both layouts are valid BIDS.
            % Resolution is shared with LaBGAScore_firstlevel_task_motion_diagnostics.
            eventsfiles = cell(size(fmriprep_noisefiles,1),1);
                for runname = 1:size(fmriprep_noisefiles,1)
                    [eventsfiles{runname},eventshow] = LaBGAScore_firstlevel_find_events(BIDSdir,derivsubjs{sub},subjrunnames{runname});
                        if isempty(eventsfiles{runname})
                            error('\\nno events.tsv found for %s %s: looked for a run-specific file in %s, then for inherited files up to %s, please check before proceeding', ...
                                derivsubjs{sub},subjrundirnames{runname},subjBIDSdir,BIDSdir);
                        end
                    fprintf('\\nevents for %s %s resolved by %s: %s\\n',derivsubjs{sub},subjrundirnames{runname},eventshow,eventsfiles{runname});
                end

            % create rundirs in subjderivdir if needed
                if ~isfolder(fullfile(subjderivdir,subjrundirnames{1}))
                    cd(subjderivdir);
                    cellfun(sm,subjrundirnames);
                end
    
            % sanity check #1: number of images & noise files
            % The model is fitted from the SMOOTHED DERIVATIVES and the fMRIPREP CONFOUNDS,
            % and those two drive the run loop, so a mismatch between them is fatal. The RAW
            % BIDS images are only read when spike_def = 'CANlab'; with spike_def = 'fMRIprep'
            % they never enter the model, so their absence - which happens when a study's raw
            % data does not live in this superdataset - is reported rather than treated as
            % fatal. Events are not counted here: under BIDS inheritance a single file can
            % serve many runs, so they are resolved per run above, where an unresolved run
            % already errors.
                if ~isequal(size(derivimgs,1),size(fmriprep_noisefiles,1))
                    error('\\nnumbers of preprocessed images (%d) and noise files (%d) do not match for %s ses-0%s; these drive the run loop, please check derivimgs and fmriprep_noisefiles before proceeding', ...
                        size(derivimgs,1),size(fmriprep_noisefiles,1),derivsubjs{sub},num2str(ses));
                elseif strcmpi(LaBGAS_options.mandatory.spike_def,'CANlab')==1 && ~isequal(size(BIDSimgs,1),size(derivimgs,1))
                    error('\\nspike_def = CANlab reads the raw BIDS images, but %s ses-0%s has %d of them against %d preprocessed images, please check before proceeding', ...
                        derivsubjs{sub},num2str(ses),size(BIDSimgs,1),size(derivimgs,1));
                elseif ~isequal(size(BIDSimgs,1),size(derivimgs,1))
                    warning('\\n%s ses-0%s has %d raw BIDS images against %d preprocessed images and %d noise files; raw images are not used with spike_def = %s, continuing', ...
                        derivsubjs{sub},num2str(ses),size(BIDSimgs,1),size(derivimgs,1),size(fmriprep_noisefiles,1),LaBGAS_options.mandatory.spike_def);
                else
                    warning('\\nnumbers of raw images, preprocessed images, and noise files match for %s ses-0%s, continuing',derivsubjs{sub},num2str(ses));
                end
                
            cd(rootdir);
            
            nr_runs{ses} = size(fmriprep_noisefiles,1);

            %% LOOP OVER RUNS: CREATE NOISE REGRESSORS, ONSETS, DURATIONS, AND PARAMETRIC MODULATORS
    
            for run = 1:nr_runs{ses}

                %% PREP WORK

                % define subdir for this run
                rundir = fullfile(subjderivdir,subjrundirnames{run});

                % move fmriprep noisefile and smoothed image into subdir if needed
                % Match names EXACTLY, test the two files independently, and resolve the image
                % from wherever it actually is. The previous version tested contains() against
                % the concatenated directory listing, i.e. on substrings, so a file whose name
                % merely contains the wanted one made the guard conclude it was already staged;
                % it also used an elseif chain, so a run missing both files only got one; and it
                % tested for the .gz rather than the unzipped .nii it had just created, so every
                % re-run copied and gunzipped every image again.
                rundirlist  = dir(rundir);
                rundirfiles = {rundirlist(~[rundirlist(:).isdir]').name};
                    if ~any(strcmp(rundirfiles,fmriprep_noisefiles{run}))
                        copyfile(fullfile(subjderivdir,fmriprep_noisefiles{run}),fullfile(rundir,fmriprep_noisefiles{run}));
                    end
                    if ~any(strcmp(rundirfiles,derivimgs{run}(1:end-3)))    % unzipped .nii not staged yet
                        if any(strcmp(rundirfiles,derivimgs{run}))          % .gz already in the run dir
                            gunzip(fullfile(rundir,derivimgs{run}));        % keep it: that is the dataset's copy
                        else                                                % flat layout, copy it in
                            copyfile(fullfile(subjderivdir,derivimgs{run}),fullfile(rundir,derivimgs{run}));
                            gunzip(fullfile(rundir,derivimgs{run}));
                            delete(fullfile(rundir,derivimgs{run}));
                        end
                    end
                    
                %% CONFOUND REGRESSOR FILES

                % load confound regressor file generated by fMRIprep into Matlab table
                % variable
                Rfull = readtable(fullfile(rundir,fmriprep_noisefiles{run}),'TreatAsEmpty','n/a','FileType', 'text', 'Delimiter', 'tab');

                % replace NaNs in first row with Os
                wh_replace = ismissing(Rfull(1,:));
                    if any(wh_replace)
                        Rfull{1, wh_replace} = zeros(1, sum(wh_replace)); % make array of zeros of the right size
                    end

                % calculate and extract confound regressors
                    if strcmpi(LaBGAS_options.mandatory.spike_def,'fMRIprep')==1 % switch would probably make more sense in this case, but this works too!

                        % define regressors in fMRIprep output
                        regs=Rfull.Properties.VariableNames;
                        spike_cols = contains(regs,'motion_outlier');
                        Rspikes=Rfull(:,spike_cols);
                        Rspikes.spikes=sum(Rspikes{:,1:end},2);
                        volume_idx = [1:height(Rfull)]; 
                        spikes = volume_idx(Rspikes.spikes==1);

                        % flag user-specified number of volumes after each spike
                        % Motion can create artifacts lasting longer than the single image we
                        % usually account for using spike id scripts. we're also going to flag the
                        % following TRs, the number of which is defined by the user. If
                        % 'LaBGAS_options.spikes.spike_additional_vols' remains unspecified, everything will proceed as
                        % it did before, meaning spikes will be identified and flagged in the
                        % creation of nuisance regressors without considering the following TRs
                        % Add them if user requested, for both nuisance_covs and dvars_spikes_regs
                            if LaBGAS_options.spikes.spike_additional_vols ~= 0
                                additional_spikes_regs = zeros(height(Rfull),size(spikes,2)*LaBGAS_options.spikes.spike_additional_vols);
                                    % This loop will create a separate column with ones in each row (TR) 
                                    % we would like to consider a nuisance regressor
                                    for spike = 1:size(spikes,2) 
                                        additional_spikes_regs(spikes(spike)+1 : spikes(spike)+LaBGAS_options.spikes.spike_additional_vols,(spike*LaBGAS_options.spikes.spike_additional_vols-(LaBGAS_options.spikes.spike_additional_vols-1)):(spike*LaBGAS_options.spikes.spike_additional_vols)) = eye(LaBGAS_options.spikes.spike_additional_vols);
                                    end
                                    clear spike
                                % if any spikes went beyond the end, trim it down
                                additional_spikes_regs = additional_spikes_regs(1:height(Rfull),:);
                                % add the additional spikes to the larger matrix
                                Rfull = [Rfull array2table(additional_spikes_regs)];
                            end

                        % remove redundant spike regressors
                        regs = Rfull.Properties.VariableNames;
                        spike_cols = contains(regs,'motion_outlier');
                        additional_spike_cols = contains(regs,'additional_spikes'); 
                        [duplicate_rows, ~] = find(sum(Rfull{:, spike_cols | additional_spike_cols}, 2)>1);
                            for row = 1:length(duplicate_rows) % This loop sets duplicate values to zero; drops them later (to keep indices the same during the loop)
                                [~,curr_cols] = find(Rfull{duplicate_rows(row),:}==1);
                                Rfull{duplicate_rows(row), curr_cols(2:end)} = 0;
                            end
                            clear row
                        Rfull = Rfull(1:height(Rfull), any(table2array(Rfull)));

                    elseif strcmpi(LaBGAS_options.mandatory.spike_def,'CANlab')==1

                        % unzip & define raw image file
                        gunzip(fullfile(subjBIDSdir,BIDSimgs{run})); % raw images are needed when LaBGAS_options.mandatory.spike_def = CANlab, which calls a function that is incompatible with .nii.gz, hence we unzip
                        uBIDSimg = dir(fullfile(subjBIDSdir,'*bold.nii'));
                        uBIDSimg = fullfile(uBIDSimg(:).folder,uBIDSimg(:).name);

                        % add in canlab spike detection (Mahalanobis distance)
                        cd(rundir);
                        [~, mahal_spikes, ~, mahal_spikes_regs, ~] = scn_session_spike_id(uBIDSimg, 'doplot', 0); % CANlab function needs to be on your Matlab path
                        delete('*.img'); % delete implicit mask .hdr/.img files generated by the CANlab function on the line above, since we don't need/use them
                        delete('*.hdr');
                        delete('qc_results.yaml');
                        delete(uBIDSimg); % delete unzipped image since we don't need it anymore and it eats up space
                        mahal_spikes_regs(:,1) = []; %drop gtrim which is the global signal
                        Rfull(:,contains(Rfull.Properties.VariableNames,'motion_outlier'))=[]; % drop fmriprep motion outliers since we do not use them when LaBGAS_options.mandatory.spike_def = CANlab, and they cause redundancies
                        Rfull = [Rfull array2table(mahal_spikes_regs)];
                        cd(rootdir);

                        % add in dvars spike regressors that are non-redundant with mahal spikes
                        dvarsZ = [0; zscore(Rfull.dvars(2:end))]; % first element of dvars always = 0, drop it from zscoring and set it to Z=0
                        dvars_spikes = find(dvarsZ > LaBGAS_options.spikes.dvars_threshold);
                        same = ismember(dvars_spikes,mahal_spikes);
                        dvars_spikes(same) = []; % drop the redundant ones
                        dvars_spikes_regs = zeros(height(Rfull),size(dvars_spikes,1));
                            for dvar=1:size(dvars_spikes,1)
                                dvars_spikes_regs(dvars_spikes(dvar),dvar) = 1;
                            end
                        Rfull = [Rfull array2table(dvars_spikes_regs)];

                        % flag user-specified number of volumes after each spike
                        % Motion can create artifacts lasting longer than the single image we
                        % usually account for using spike id scripts. we're also going to flag the
                        % following TRs, the number of which is defined by the user. If
                        % 'LaBGAS_options.spikes.spike_additional_vols' remains unspecified, everything will proceed as
                        % it did before, meaning spikes will be identified and flagged in the
                        % creation of nuisance regressors without considering the following TRs
                        % Add them if user requested, for both nuisance_covs and dvars_spikes_regs
                            if LaBGAS_options.spikes.spike_additional_vols ~= 0
                                % concatenate generated spike and DVARS regs. We
                                % would like to flag subsequent TR's with respect to both of these
                                % measures.
                                spikes = [mahal_spikes;dvars_spikes];
                                additional_spikes_regs = zeros(size(mahal_spikes_regs,1),size(spikes,1)*LaBGAS_options.spikes.spike_additional_vols);
                                    % This loop will create a separate column with ones in each row (TR) 
                                    % we would like to consider a nuisance regressor
                                    % Performs this function for spikes and DVARS. 
                                    for spike = 1:size(spikes,1) 
                                        additional_spikes_regs(spikes(spike)+1 : spikes(spike)+spike_additional_vols,(spike*spike_additional_vols-(spike_additional_vols-1)):(spike*spike_additional_vols)) = eye(spike_additional_vols);
                                    end
                                    clear spike
                                % if any spikes went beyond the end, trim it down
                                additional_spikes_regs = additional_spikes_regs(1:height(Rfull),:);
                                % add the additional spikes to the larger matrix
                                Rfull = [Rfull array2table(additional_spikes_regs)];
                            end

                        % remove redundant spike regressors
                        regs = Rfull.Properties.VariableNames;
                        spike_cols = contains(regs,'mahal_spikes'); 
                        dvars_cols = contains(regs,'dvars_spikes'); 
                        additional_spike_cols = contains(regs,'additional_spikes'); 

                        [duplicate_rows, ~] = find(sum(Rfull{:, spike_cols | dvars_cols | additional_spike_cols}, 2)>1);
                        % set duplicate values to zero; drops them later (to keep indices the same during the loop)
                            for row = 1:size(duplicate_rows,1) 
                                [~,curr_cols] = find(Rfull{duplicate_rows(row),:}==1);
                                Rfull{duplicate_rows(row), curr_cols(2:end)} = 0;
                            end
                            clear row
                        Rfull = Rfull(1:size(mahal_spikes_regs,1), any(table2array(Rfull)));
                    else
                        error('\ninvalid LaBGAS_options.mandatory.spike_def option %s specified in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct.m, please check before proceeding', LaBGAS_options.mandatory.spike_def)
                    end

                % Select confound and spike regressors to return for use in GLM 
                regsfull = Rfull.Properties.VariableNames;
                motion_cols = contains(regsfull,'rot') | contains(regsfull,'trans');
                motion_cols_no_quad = (contains(regsfull,'rot') | contains(regsfull,'trans')) & ~contains(regsfull,'power2');
                spike_cols = contains(regsfull,'mahal_spikes') | contains(regsfull,'motion_outlier'); 
                dvars_cols = contains(regsfull,'dvars_spikes'); 
                additional_spike_cols = contains(regsfull,'additional_spikes'); 
                    if LaBGAS_options.movement_reg_quadratic
                        Rmotion = Rfull(:,motion_cols);
                    else
                        Rmotion = Rfull(:,motion_cols_no_quad);
                    end
                Rspikes = Rfull(:,spike_cols | dvars_cols | additional_spike_cols);
                Rcsf = table(Rfull.csf,'VariableNames',{'csf'});

                % recalculate derivatives, z-score, and recalculate
                % quadratics to orthogonalize
                regsmotion = Rmotion.Properties.VariableNames;
                regsnot2keep = contains(regsmotion,'derivative') | contains(regsmotion,'power');
                regsderiv = regsmotion(~contains(regsmotion,'power'));
                regsderiv = regsderiv(contains(regsderiv,'derivative'));
                Rmotion = Rmotion(:,~regsnot2keep);
                deriv = @(x) gradient(x);
                Rmotionderiv = varfun(deriv,Rmotion);
                    for regderiv = 1:size(Rmotionderiv.Properties.VariableNames,2)
                        Rmotionderiv.Properties.VariableNames{regderiv} = regsderiv{regderiv};
                    end
                Rmotionderiv = [Rmotion,Rmotionderiv];
                regsmotion2 = Rmotionderiv.Properties.VariableNames;
                zscore = @(x) zscore(x);
                Rmotionzscore = varfun(zscore,Rmotionderiv);
                    for regz = 1:size(Rmotionzscore.Properties.VariableNames,2)
                        Rmotionzscore.Properties.VariableNames{regz} = regsmotion2{regz};
                    end

                    if LaBGAS_options.movement_reg_quadratic
                        quad = @(x) x.^ 2;
                        Rmotionquad = varfun(quad,Rmotionzscore);
                        Rmotionfinal = [Rmotionzscore,Rmotionquad];
                    else Rmotionfinal = Rmotionzscore;
                    end
                R = [Rmotionfinal,Rspikes,Rcsf];

                % get row indices for spikes for later use
                Rspikes.spikes=sum(Rspikes{:,1:end},2);
                volume_idx = [1:height(Rfull)]; 
                spikes = volume_idx(Rspikes.spikes==1)';

                % compute and output how many spikes total
                n_spike_regs = sum(dvars_cols | spike_cols | additional_spike_cols);
                n_spike_regs_percent = n_spike_regs / height(Rfull);

                % print warning if #volumes identified as spikes exceeds
                % user-defined threshold
                    if n_spike_regs_percent > LaBGAS_options.mandatory.spikes_percent_threshold
                        warning('\nnumber of volumes identified as spikes exceeds threshold %1.2f in %s',LaBGAS_options.mandatory.spikes_percent_threshold,subjrunnames{run})
                    end

                % save confound regressors as matrix named R for use in
                % SPM/CANlab GLM model tools
                R=table2array(R);

                % define and create subdir for model
                runmodeldir = fullfile(rundir,DSGN.modelingfilesdir);
                    if ~exist(runmodeldir,'dir')
                        mkdir(runmodeldir);
                    end

                % write confound regressors
                filename_noise_regs = fullfile(runmodeldir,DSGN.multireg);
                save(filename_noise_regs,'R');

                clear Rmotion* Rcsf Rspikes
                
                %% EVENTS FILES

                % read events.tsv files
                O = readtable(eventsfiles{run},'FileType', 'text', 'Delimiter', 'tab');
                O.trial_type = categorical(O.trial_type);
                
                % create run indices for DSGN.conditions/pmods 
                % to handle missing runs and multiple sessions
                % NOTE: only works for up to four runs per session for now!
                
                if ses > 1
                    
                    % run_idx_DSGN maps this subject's PRESENT runs onto the DSGN condition
                    % slots, which are numbered for the FULL run set. Cleared first so that a
                    % branch failing to set it cannot silently reuse the previous run's value
                    % and pair this run with the wrong condition - which is what a
                    % 'rund_idx_DSGN' typo did here until 2026-09-07, in sessions where only
                    % run-4 survived. NaN makes that a loud failure at the DSGN.conditions
                    % index below instead of a silently mislabelled run.
                    run_idx_DSGN = NaN;

                    if nr_runs{ses} < size(rundirnames,1)
                    
                        if contains(fmriprep_noisefiles{run},'run-1')
                            run_idx_DSGN = run + (size(rundirnames,1)*(ses-1));
                        elseif contains(fmriprep_noisefiles{run},'run-2')
                            if run == 1 % run 1 is missing
                                run_idx_DSGN = run + 1 + (size(rundirnames,1)*(ses-1));
                            else % run 1 is not missing
                                run_idx_DSGN = run + (size(rundirnames,1)*(ses-1));
                            end
                        elseif contains(fmriprep_noisefiles{run},'run-3')
                            if run == 1 % run 1 & 2 missing
                                run_idx_DSGN = run + 2 + (size(rundirnames,1)*(ses-1));
                            elseif run == 2 % run 1 or 2 missing
                                run_idx_DSGN = run + 1 + (size(rundirnames,1)*(ses-1));
                            else
                                run_idx_DSGN = run + (size(rundirnames,1)*(ses-1));
                            end
                        else
                            if run == 1 % run 1-3 missing
                                run_idx_DSGN = run + 3 + (size(rundirnames,1)*(ses-1));
                            elseif run == 2 % 2 of the previous runs missing
                                run_idx_DSGN = run + 2 + (size(rundirnames,1)*(ses-1));
                            elseif run == 3 % 1 of the previous runs missing
                                run_idx_DSGN = run + 1 + (size(rundirnames,1)*(ses-1));
                            else
                                run_idx_DSGN = run + (size(rundirnames,1)*(ses-1));
                            end
                        end
                        
                    else
                        
                       run_idx_DSGN = run + (size(rundirnames,1)*(ses-1)); 
                        
                    end
                    
                elseif ses == 1
                    
                    % run_idx_DSGN maps this subject's PRESENT runs onto the DSGN condition
                    % slots, which are numbered for the FULL run set. Cleared first so that a
                    % branch failing to set it cannot silently reuse the previous run's value
                    % and pair this run with the wrong condition - which is what a
                    % 'rund_idx_DSGN' typo did here until 2026-09-07, in sessions where only
                    % run-4 survived. NaN makes that a loud failure at the DSGN.conditions
                    % index below instead of a silently mislabelled run.
                    run_idx_DSGN = NaN;

                    if nr_runs{ses} < size(rundirnames,1)
                    
                        if contains(fmriprep_noisefiles{run},'run-1')
                            run_idx_DSGN = run;
                        elseif contains(fmriprep_noisefiles{run},'run-2')
                            if run == 1 % run 1 is missing
                                run_idx_DSGN = run + 1;
                            else % run 1 is not missing
                                run_idx_DSGN = run;
                            end
                        elseif contains(fmriprep_noisefiles{run},'run-3')
                            if run == 1 % run 1 & 2 missing
                                run_idx_DSGN = run + 2;
                            elseif run == 2 % run 1 or 2 missing
                                run_idx_DSGN = run + 1;
                            else
                                run_idx_DSGN = run;
                            end
                        else
                            if run == 1 % run 1-3 missing
                                run_idx_DSGN = run + 3;
                            elseif run == 2 % 2 of the previous runs missing
                                run_idx_DSGN = run + 2;
                            elseif run == 3 % 1 of the previous runs missing
                                run_idx_DSGN = run + 1;
                            else
                                run_idx_DSGN = run;
                            end
                        end
                        
                    else
                        
                       run_idx_DSGN = run; 
                        
                    end
                    
                end

                % sanity check #2: conditions

                cat_conds = reordercats(categorical(DSGN.conditions{run_idx_DSGN}));
                cat_conds = categories(cat_conds);
                cat_trial_type = cellstr(unique(O.trial_type));

                if sum(contains(cat_conds,cat_trial_type)) ~= size(cat_conds,1)
                    error('\nconditions in %s do not correspond with conditions in DSGN structure, please check before proceeding',eventsfiles{run})
                else 
                    warning('\nconditions in %s correspond with conditions in DSGN structure, continuing',eventsfiles{run})
                end

                % omit trials that coincide with spikes if that option is chosen
                    if strcmpi(LaBGAS_options.mandatory.omit_spike_trials,'yes')==1
                        same=ismember(O.onset,spikes); % identify trials for which onset coincides with spike
                        O(same,:)=[]; % get rid of trials coinciding with spikes
                    elseif strcmpi(LaBGAS_options.mandatory.omit_spike_trials,'no')==1
                    else
                        error('\ninvalid LaBGAS_options.mandatory.omit_spike_trials option %s set in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct.m',LaBGAS_options.mandatory.omit_spike_trials)
                    end

                % initialize structures for conditions

                for cond = 1:size(DSGN.conditions{run_idx_DSGN},2) 
                    cond_struct{cond} = struct('name',{DSGN.conditions{run_idx_DSGN}(cond)}, ...
                    'onset',{{[]}}, ...
                    'duration',{{[]}}); 
                end

                clear cond

                % fill structures with onsets and durations
                    for trial = 1:size(O.trial_type,1)
                        cond = 1;
                       while cond < size(DSGN.conditions{run_idx_DSGN},2) + 1
                            if contains(DSGN.conditions{run_idx_DSGN}{cond},char(O.trial_type(trial)))
                                        cond_struct{cond}.onset{1} = [cond_struct{cond}.onset{1},O.onset(trial)];
                                        cond_struct{cond}.duration{1} = [cond_struct{cond}.duration{1},O.duration(trial)];
                            end
                        cond = cond + 1;
                        end
                        continue
                    end

                    clear trial cond

                % create and plot design including conditions of no interest, and
                % save figure

                if LaBGAS_options.display.plotdesign

                    nii = dir(fullfile(rundir,'*.nii')).name;
                    nii_hdr = read_hdr(fullfile(rundir,nii)); % reads Nifti header of smoothed image into a structure

                        if isfield(DSGN,'convolution')
                            switch DSGN.convolution.type
                                case 'hrf'
                                    if DSGN.convolution.time == 0
                                        hrf_name = spm_hrf(1);
                                    elseif DSGN.convolution.time == 1
                                        if DSGN.convolution.dispersion == 0
                                            hrf_name = 'hrf (with time derivative)';
                                        elseif DSGN.convolution.dispersion == 1
                                            hrf_name = 'hrf (with time and dispersion derivatives)';
                                        else
                                            error('\nUnrecognized convolution type: %s',DSGN.convolution.dispersion)
                                        end
                                    else
                                       error('\nUnrecognized convolution type: %s',DSGN.convolution.type)
                                    end
                                case 'fir'
                                    hrf_name = 'Finite Impulse Response';
                                otherwise
                                    error('\nUnrecognized convolution type: %s',DSGN.convolution.type)
                            end
                        else
                            hrf_name = spm_hrf(1);
                        end                                

                    ons_durs = cell(1,size(cat_conds,1));
                    
                           for cond = 1:size(DSGN.conditions{run_idx_DSGN},2)
                                ons_durs{cond}(:,1) = cond_struct{1,cond}.onset{1};
                                ons_durs{cond}(:,2) = cond_struct{1,cond}.duration{1};
                           end

                        clear cond

                    [Xfull,~,~,hrf_full] = onsets2fmridesign(ons_durs,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name);    

                    f1 = figure;

                    subplot(2,1,1);
                    plotDesign(ons_durs,[],DSGN.tr,'samefig','basisset',hrf_name);
                    ax1 = gca;
                    ax1.TickLabelInterpreter = 'none';
                    ax1.YTick = [1:size(DSGN.conditions{run_idx_DSGN},2)];
                    ax1.YTickLabel = (DSGN.conditions{run_idx_DSGN});
                    ax1.YLabel.String = 'condition';
                    ax1.YLabel.FontSize = 12;
                    ax1.YLabel.FontWeight = 'bold';
                    ax1.XLabel.FontSize = 12;
                    ax1.XLabel.FontWeight = 'bold';
                    ax1.FontSize = 11;
                    ax1.Title.FontSize = 14;
                    ax1.Title.FontWeight = 'bold';
                    ax1.TitleHorizontalAlignment = 'left';

                    subplot(2,1,2);
                    imagesc(zscore(Xfull(:,1:end-1)));
                    colorbar
                    ax2 = gca;
                    ax2.TickLabelInterpreter = 'none';
                    ax2.XTick = [1:size(DSGN.conditions{run_idx_DSGN},2)];
                    ax2.XTickLabel = (DSGN.conditions{run_idx_DSGN});
                    ax2.XTickLabelRotation = 45;
                    ax2.XLabel.String = 'condition';
                    ax2.XLabel.FontSize = 12;
                    ax2.XLabel.FontWeight = 'bold';
                    ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                    ax2.YLabel.FontSize = 12;
                    ax2.YLabel.FontWeight = 'bold';
                    ax2.FontSize = 11;
                    ax2.Title.FontSize = 14;
                    ax2.Title.String = 'Design matrix';
                    ax2.Title.FontWeight = 'bold';
                    ax2.TitleHorizontalAlignment = 'left';

                    % sub is the numeric loop index (for sub = 1:size(derivsubjs,1)), so the
                    % former sub{1} threw "Cell contents reference from a non-cell array
                    % object" here - i.e. this branch crashed whenever design plots were
                    % made, which is the default. The run dir also went into the filename
                    % with a leading space.
                    sgtitle([derivsubjs{sub},' ses-0',num2str(ses),' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');
                    % size the canvas explicitly rather than relying on 'maximized', which is a
                    % no-op without a window manager: headless the figure stays at MATLAB's
                    % default 560x420 and the design panels come out cramped, with point-based
                    % fonts rendering relatively too large. Called here, after all plotting, as
                    % plugin_set_figure_size requires.
                    plugin_set_figure_size('fig', f1);

                    print(f1,fullfile(runmodeldir,['design_',derivsubjs{sub},'_ses-0',num2str(ses),'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                    clear f1 ax1 ax2

                end % if loop plotdesign option
                
                
                %% PARAMETRIC MODULATORS IF SPECIFIED
                
                if isfield(DSGN,'pmods')
                    
                    % prep work for parametric modulators
                    
                    O.Properties.VariableNames(categorical(O.Properties.VariableNames) == LaBGAS_options.pmods.pmod_name) = {'pmod'};

                    mean_pmod_run = mean(O.pmod,'omitnan'); % this demeans pmods per run rather than condition (as spm does), which may be useful in some cases, see https://www.researchgate.net/post/How_to_define_parametric_modulators_for_multiple_conditions_in_SPM
                        
                        for trial = 1:height(O)
                            if ~isnan(O.pmod(trial))
                                O.pmod_demean_run(trial) = O.pmod(trial) - mean_pmod_run;
                            else
                                O.pmod_demean_run(trial) = O.pmod(trial);
                            end
                        end

                    clear trial
                            
                        for cond = 1:size(DSGN.pmods{run_idx_DSGN},2)

                            for trial = 1:height(O)
                                idx_cond(trial,1) = contains(DSGN.conditions{run_idx_DSGN}{cond},char(O.trial_type(trial)));
                            end

                            mean_pmod_cond{cond} = mean(O.pmod(idx_cond)); % this demeans pmods per condition, as spm does; changed from original script to allow different condition names in different runs, to be tested

                            clear idx_cond

                            for trial = 1:height(O)
                                if ~isnan(O.pmod(trial))
                                    if contains(DSGN.conditions{run_idx_DSGN}{cond},char(O.trial_type(trial))) % changed from original script to allow different condition names in different runs, to be tested
                                        O.pmod_demean_cond(trial) = O.pmod(trial) - mean_pmod_cond{cond};
                                    else
                                        continue
                                    end
                                else
                                    O.pmod_demean_cond(trial) = O.pmod(trial);
                                end
                            end

                            clear trial

                        end
                        
                    clear cond

                    % add pmods to structures for conditions of interest
                                
                        for pmod = 1:size(DSGN.pmods{run_idx_DSGN},2)
                            cond_struct{pmod}.pmod = struct('name',{DSGN.pmods{run_idx_DSGN}(pmod)}, ...
                                'param',{{[]}}, ...
                                'poly',{{LaBGAS_options.pmods.pmod_polynom}});
                            pmod_demean_run_struct{pmod}.pmod = struct('name',{strcat(DSGN.pmods{run_idx_DSGN}(pmod),'_demeaned_run')}, ...
                                'param',{{[]}}, ...
                                'poly',{{LaBGAS_options.pmods.pmod_polynom}}); % structure for demeaned pmods per run
                            pmod_demean_cond_struct{pmod}.pmod = struct('name',{strcat(DSGN.pmods{run_idx_DSGN}(pmod),'_demeaned_cond')}, ...
                                'param',{{[]}}, ...
                                'poly',{{LaBGAS_options.pmods.pmod_polynom}}); % structure for demeaned pmods per condition
                                if LaBGAS_options.pmods.pmod_ortho_off
                                    cond_struct{pmod}.orth = {[0]};
                                end
                        end

                    clear pmod
                        
                    % fill pmod fields in structures for conditions of interest
                            
                        for trial = 1:size(O.trial_type,1)
                            pmod = 1;
                            while pmod < size(DSGN.pmods{run_idx_DSGN},2) + 1
                                if contains(DSGN.conditions{run_idx_DSGN}{pmod},char(O.trial_type(trial))) % changed from original script to allow different condition names in different runs, to be tested
                                       cond_struct{pmod}.pmod.param{1} = [cond_struct{pmod}.pmod.param{1},O.pmod(trial)];
                                       pmod_demean_run_struct{pmod}.pmod.param{1} = [pmod_demean_run_struct{pmod}.pmod.param{1},O.pmod_demean_run(trial)];
                                       pmod_demean_cond_struct{pmod}.pmod.param{1} = [pmod_demean_cond_struct{pmod}.pmod.param{1},O.pmod_demean_cond(trial)];
                                       if LaBGAS_options.pmods.pmod_ortho_off
                                           cond_struct{pmod}.orth = {[0]};
                                       end
                                end
                            pmod = pmod + 1;
                            end
                            continue
                        end

                        clear pmod trial

                    % get design matrix and plot

                    if LaBGAS_options.display.plotdesign
                                
                        ons_durs_int = cell(1,size(DSGN.pmods{run_idx_DSGN},2));
                        pmods_raw = cell(1,size(DSGN.pmods{run_idx_DSGN},2));
                        pmods_demean_run = cell(1,size(DSGN.pmods{run_idx_DSGN},2));
                        pmods_demean_cond = cell(1,size(DSGN.pmods{run_idx_DSGN},2));

                            for cond = 1:size(DSGN.pmods{run_idx_DSGN},2)
                                    ons_durs_int{cond}(:,1) = cond_struct{cond}.onset{1};
                                    ons_durs_int{cond}(:,2) = cond_struct{cond}.duration{1};
                                    pmods_raw{cond}(:,1) = cond_struct{cond}.pmod.param{1};
                                    pmods_demean_run{cond}(:,1) = pmod_demean_run_struct{cond}.pmod.param{1};
                                    pmods_demean_cond{cond}(:,1) = pmod_demean_cond_struct{cond}.pmod.param{1};
                            end

                        clear cond

                            switch LaBGAS_options.pmods.pmod_type
                                
                                case 'parametric_singleregressor'
                                    
                                    [X_pmod_raw,~,~,hrf_pmod_raw] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name,'parametric_singleregressor',pmods_raw);

                                    f2 = figure;

                                    colors = get(gcf, 'DefaultAxesColorOrder');
                                    colors = mat2cell(colors, ones(size(colors, 1), 1), 3);

                                    subplot(2,1,1);
                                    plot_matrix_cols(zscore(X_pmod_raw(:,1:end-1)),'horizontal',[],colors,3,[0 nii_hdr.tdim]);
                                    ax1 = gca;
                                    ax1.TickLabelInterpreter = 'none';
                                    ax1.YTick = [1:size(DSGN.pmods{run_idx_DSGN},2)];
                                    ax1.YTickLabel = DSGN.pmods{run};
                                    ax1.YLabel.String = 'condition';
                                    ax1.YLabel.FontSize = 12;
                                    ax1.YLabel.FontWeight = 'bold';
                                    ax1.XLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                    ax1.XLabel.FontSize = 12;
                                    ax1.XLabel.FontWeight = 'bold';
                                    ax1.XLim = [0 (nii_hdr.tdim + 2)];
                                    ax1.FontSize = 11;
                                    ax1.Title.String = 'Predicted activity';
                                    ax1.Title.FontSize = 14;
                                    ax1.Title.FontWeight = 'bold';
                                    ax1.TitleHorizontalAlignment = 'left';

                                    subplot(2,1,2);
                                    imagesc(zscore(X_pmod_raw(:,1:end-1)));
                                    colorbar
                                    ax2 = gca;
                                    ax2.TickLabelInterpreter = 'none';
                                    ax2.XTick = [1:size(DSGN.pmods{run_idx_DSGN},2)];
                                    ax2.XTickLabel = (DSGN.pmods{run_idx_DSGN});
                                    ax2.XTickLabelRotation = 45;
                                    ax2.XLabel.String = 'condition';
                                    ax2.XLabel.FontSize = 12;
                                    ax2.XLabel.FontWeight = 'bold';
                                    ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                    ax2.YLabel.FontSize = 12;
                                    ax2.YLabel.FontWeight = 'bold';
                                    ax2.FontSize = 11;
                                    ax2.Title.FontSize = 14;
                                    ax2.Title.String = 'Design matrix';
                                    ax2.Title.FontWeight = 'bold';
                                    ax2.TitleHorizontalAlignment = 'left';

                                    sgtitle([derivsubjs{sub},' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');

                                    % size the canvas explicitly rather than relying on 'maximized', which is a
                                    % no-op without a window manager: headless the figure stays at MATLAB's
                                    % default 560x420 and the design panels come out cramped, with point-based
                                    % fonts rendering relatively too large. Called here, after all plotting, as
                                    % plugin_set_figure_size requires.
                                    plugin_set_figure_size('fig', f2);

                                    print(f2,fullfile(runmodeldir,['design_',LaBGAS_options.pmods.pmod_type,'_',derivsubjs{sub},'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                                    clear f2 ax1 ax2

                                case 'parametric_standard'
                                    
                                    [X_unmod,delta_unmod,delta_hires_unmod,hrf_unmod] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name);  
                                    [X_pmod_run,delta,delta_hires,hrf_pmod] = onsets2fmridesign(ons_durs_int,DSGN.tr,nii_hdr.tdim .*DSGN.tr, hrf_name,'parametric_singleregressor',pmods_demean_cond); % unclear what to add as first column in matrix following 'parametric_standard' option

                                    f2 = figure;

                                    colors = get(gcf, 'DefaultAxesColorOrder');
                                    colors = mat2cell(colors, ones(size(colors, 1), 1), 3);

                                    subplot(2,2,[1 2]);
                                    l1 = plot_matrix_cols(zscore(X_unmod(:,1:end-1)),'horizontal',[],colors,3,[0 nii_hdr.tdim]);
                                    ax1 = gca;
                                    ax1.TickLabelInterpreter = 'none';
                                    ax1.YTick = [1:size(DSGN.pmods{run_idx_DSGN},2)];
                                    ax1.YTickLabel = DSGN.conditions{run_idx_DSGN}(1:size(DSGN.pmods{run_idx_DSGN},2));
                                    ax1.YLabel.String = 'condition';
                                    ax1.YLabel.FontSize = 12;
                                    ax1.YLabel.FontWeight = 'bold';
                                    ax1.XLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                    ax1.XLabel.FontSize = 12;
                                    ax1.XLabel.FontWeight = 'bold';
                                    ax1.XLim = [0 (nii_hdr.tdim + 2)];
                                    ax1.FontSize = 11;
                                    ax1.Title.String = 'Predicted activity';
                                    ax1.Title.FontSize = 14;
                                    ax1.Title.FontWeight = 'bold';
                                    ax1.TitleHorizontalAlignment = 'left';

                                    hold on

                                    l2 = plot_matrix_cols(zscore(X_pmod_run(:,1:end-1)),'horizontal',[],colors,1.5,[0 nii_hdr.tdim]);
                                     for line = 1:size(l2,2)
                                         l2(line).LineStyle = '--';
                                     end

                                    hold off

                                    subplot(2,2,3);
                                    imagesc(zscore(X_unmod(:,1:end-1)));
                                    colorbar
                                    ax2 = gca;
                                    ax2.TickLabelInterpreter = 'none';
                                    ax2.XTick = [1:size(DSGN.pmods{run_idx_DSGN},2)];
                                    ax2.XTickLabel = DSGN.conditions{run_idx_DSGN}(1:size(DSGN.pmods{run_idx_DSGN},2));
                                    ax2.XTickLabelRotation = 45;
                                    ax2.XLabel.String = 'condition';
                                    ax2.XLabel.FontSize = 12;
                                    ax2.XLabel.FontWeight = 'bold';
                                    ax2.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                    ax2.YLabel.FontSize = 12;
                                    ax2.YLabel.FontWeight = 'bold';
                                    ax2.FontSize = 11;
                                    ax2.Title.FontSize = 14;
                                    ax2.Title.String = 'Design matrix unmodulated';
                                    ax2.Title.FontWeight = 'bold';
                                    ax2.TitleHorizontalAlignment = 'left';

                                    subplot(2,2,4);
                                    imagesc(zscore(X_pmod_run(:,1:end-1)));
                                    colorbar
                                    ax3 = gca;
                                    ax3.TickLabelInterpreter = 'none';
                                    ax3.XTick = [1:size(DSGN.pmods{run_idx_DSGN},2)];
                                    ax3.XTickLabel = DSGN.pmods{run_idx_DSGN};
                                    ax3.XTickLabelRotation = 45;
                                    ax3.XLabel.String = 'condition';
                                    ax3.XLabel.FontSize = 12;
                                    ax3.XLabel.FontWeight = 'bold';
                                    ax3.YLabel.String = ['#volume (TR = ',num2str(DSGN.tr),' sec)']; 
                                    ax3.YLabel.FontSize = 12;
                                    ax3.YLabel.FontWeight = 'bold';
                                    ax3.FontSize = 11;
                                    ax3.Title.FontSize = 14;
                                    ax3.Title.String = 'Design matrix modulated';
                                    ax3.Title.FontWeight = 'bold';
                                    ax3.TitleHorizontalAlignment = 'left';

                                    sgtitle([derivsubjs{sub},' ',subjrundirnames{run}],'Color','red','FontSize',18, 'FontWeight','bold');

                                    % size the canvas explicitly rather than relying on 'maximized', which is a
                                    % no-op without a window manager: headless the figure stays at MATLAB's
                                    % default 560x420 and the design panels come out cramped, with point-based
                                    % fonts rendering relatively too large. Called here, after all plotting, as
                                    % plugin_set_figure_size requires.
                                    plugin_set_figure_size('fig', f2);

                                    print(f2,fullfile(runmodeldir,['design_',LaBGAS_options.pmods.pmod_type,'_',derivsubjs{sub},'_',subjrundirnames{run},'.png']),'-dpng','-r300');

                                    clear f2 ax1 ax2 ax3 l1 l2

                                otherwise
                                    error('\nInvalid LaBGAS_options.pmods.pmod_type option %s specified in <study_name>_firstlevel_<mx>_s1_options_dsgn_struct, please check before proceeding',LaBGAS_options.pmods.pmod_type)

                            end % switch pmod_type

                    end % if loop plotdesign

                end % if loop pmods
                
                %% SAVE DESIGN FILES

                for cond = 1:size(DSGN.conditions{1},2)
                    struct = cond_struct{cond};
                    save(fullfile(runmodeldir,char(cond_struct{cond}.name)),'-struct','struct');
                    clear struct
                end

                clear cond

            end % for loop runs
            
        end % for loop sessions 
        
    end % if loop nr_sess
    
    
    %% FIT FIRST LEVEL MODEL
    
    fprintf('\nRunning on subject directory %s\n',DSGN.subjects{sub});
    canlab_glm_subject_levels_old(DSGN,'subjects',DSGN.subjects(sub),'overwrite','nolinks','noreview');
    
            if isfield(DSGN,'singletrials') && ~isempty(DSGN.singletrials) % same guard as LaBGAScore_firstlevel_s3_diagnose_model.m: an empty DSGN.singletrials must not enter this block
            
            load(fullfile(subjfirstdir,'SPM.mat'));
            betas = SPM.xX.name;
            
                for cond = 1:size(DSGN.singletrials{1},2)
                    if DSGN.singletrials{1}{cond}
                        betas_cond{cond} = betas(contains(betas,DSGN.conditions{1}{cond}));
                    end
                end
                
            betas_ofint = {}; % preallocate
            trial=1;
            
                while trial <= size(betas_cond,2)
                    betas_ofint = [betas_ofint,betas_cond{trial}];
                    trial=trial+1;
                end
                
            clear trial
                
            weights = cell(1,size(betas_ofint,2)); % preallocate
            connames = cell(1,size(betas_ofint,2)); % preallocate
            
                for trial = 1:size(betas_ofint,2)
                    weights{trial} = strcmp(betas_ofint{trial},betas);
                    weights{trial} = double(weights{trial});
                    connames{trial} = betas_ofint{trial};
                    betas_ofint{trial} = {{betas_ofint{trial}}};
                end

            [matlabbatch,connames,contrast_vectors] = canlab_spm_contrast_job_single_trials_lukasvo(subjfirstdir,betas_ofint,'weights',weights,'names',connames,'nodelete');

        end
    
    
    %% DIAGNOSE FIRST LEVEL MODEL
    
    if LaBGAS_options.display.plotdesign || LaBGAS_options.display.plotmontages
    
        subjfirstdiagnosedir = fullfile(subjfirstdir,'diagnostics');
            if ~exist(subjfirstdiagnosedir,'dir')
                mkdir(subjfirstdiagnosedir);
            end

        cd(subjfirstdiagnosedir);

        % where the machine-readable provenance record goes; follows the layout
        % LaBGAScore_prov_resolve_retrospective uses at first level, i.e.
        % <modeldir>/provenance rather than the results/notes tree it uses at
        % second level, with a per-subject subdir because this script runs once
        % per subject and the record filename carries only the script name
        subjfirstprovdir = fullfile(DSGN.modeldir,'provenance',derivsubjs{sub});

        % STUDY-SPECIFIC: replace LaBGAScore with name of study-specific script in code below
        % NOTE: LaBGAScore_prov_publish (clean/) replaces the bare publish() call,
        %       adding a Provenance section to the html report recording the commit
        %       of every dependency this run reached, plus a .tsv/.mat copy in
        %       subjfirstprovdir - see clean/README_provenance.md
        %       maxHeight/maxWidth are deliberately NOT passed, matching the
        %       second-level scripts. publish() honours them by resizing the .png
        %       on disk, so any detail they remove is gone permanently. They were
        %       inert here anyway once the figures are sized by
        %       plugin_set_figure_size: 12 x 7.5 in is 864 x 540 px, comfortably
        %       inside the 1600 x 800 they used to impose.
        LaBGAScore_prov_publish('LaBGAScore_firstlevel_s3_diagnose_model.m',subjfirstdiagnosedir, ...
            'savedir',subjfirstprovdir);
        delete('High_pass_filter_analysis.png','Variance_Inflation.png','LaBGAScore_firstlevel_s3_diagnose_model.png'); % getting rid of some redundant output images due to the use of publish()
        
    end
    
    cd(rootdir);
    
    
end % for loop subjects 