%% LaBGAScore_mrs_run_osprey_Philips.m
%
%
% *USAGE*
%
% This script runs the Osprey analysis of single-voxel MRS data organized
% according to standard LaBGAS file organization, one voxel at a time, and
% exports one results spreadsheet per voxel, more specifically
%
% 1. set the study-specific options: scanner, study prefix, results_suffix,
%   voxel names, sequence label, quantification method and number of
%   sessions
%
% 2. define directories by calling <study_prefix>_prep_s0_define_directories,
%   and check that the derivatives and secondlevel subdatasets exist
%   NOTE: s0 errors unless sourcedata, BIDS and derivatives/fmriprep hold
%       the same subjects
%
% 3. unannex the T1w images in the BIDS subdataset (git annex unannex), so
%   that Osprey's coregistration and segmentation can read them as plain
%   files
%
% 4. for every voxel, load the study's Osprey jobfile with OspreyJob
%   NOTE: the jobfile is the study's renamed copy of
%       LaBGAScore_mrs_osprey_jobfile_Philips.m (nr_sess > 1) or
%       LaBGAScore_mrs_osprey_single_sess_jobfile_Philips.m (nr_sess = 1),
%       named [study_prefix]_mrs_s0_osprey_jobfile_[voxel]_Philips.m or
%       [study_prefix]_mrs_s0_osprey_single_sess_jobfile_[voxel]_Philips.m,
%       with _[results_suffix] appended when results_suffix is set; one
%       jobfile per voxel (and per results_suffix), in code/mrs
%   NOTE: OspreyJob runs the jobfile in its own workspace, so the jobfile
%       cannot see the variables set here: results_suffix (and voxel name,
%       rootdir) must be set in the jobfile too. This script checks that
%       the jobfile's output folder and stat file are the ones it expects,
%       and errors if not
%
% 5. write the stat file (subject and session per dataset) from the list
%   of files OspreyJob loaded, so its rows are by construction in the same
%   order as Osprey's results
%
% 6. run the Osprey modules: OspreyLoad, OspreyProcess, OspreyFit,
%   OspreyCoreg, OspreySeg, OspreyQuantify, OspreyOverview
%
% 7. read Osprey's subject list, quality metrics, quantification results
%   and tissue fractions, check that they have one row per dataset and the
%   same subjects in the same order, and write them side by side to
%   secondlevel/mrs/[voxel]/OspreyTestResults_[voxel]_Philips[_suffix].xlsx
%
% Script should be run from the root directory of the superdataset, e.g.
% /data/proj_cfs, since rootdir is set to pwd by s0.
%
% The derivatives & secondlevel subdatasets should be created using
% datalad commands prior to running this script. If this is not the case,
% it will error out.
%
%
% *OPTIONS*
%
% * scanner           'Philips' or 'GE', brand of scanner on which data were
%                     acquired; part of the jobfile, output folder and
%                     results file names
%
% * study_prefix      prefix used for all scripts in this study, used to
%                     call [study_prefix]_prep_s0_define_directories and to
%                     find the jobfiles, STUDY-SPECIFIC
%
% * results_suffix    '' (default) for one analysis per voxel; set to e.g.
%                     'Prob_L1' to run another analysis with different
%                     settings on the same voxel, with its own jobfile,
%                     output folder, stat file and results file. Must be
%                     set to the same value in that jobfile
%
% * voxelnames        cell array with voxel names, in the same order as
%                     they were acquired, STUDY-SPECIFIC
%
% * acq_type          type of MRS sequence, used in the BIDS label as
%                     'acq-[voxelname][acq_type]'
%
% * quant_method      'TissCorrWaterScaled' or 'tCr', quantification method
%                     exported to the results file; TissCorrWaterScaled can
%                     be considered the LaBGAS default, but to be discussed
%                     with Lukas (and Melina) per study!
%
% * nr_sess           number of sessions in the experiment
%
%
% *DEPENDENCIES*
%
% Osprey (https://github.com/schorschinho/osprey) on the Matlab path WITH
% subfolders
%
% spm12 on Matlab path WITHOUT subdirectories (used by OspreyCoreg and
% OspreySeg)
%
% git-annex on the system path (step 3)
%
%
% *NOTES*
%
% 1. example of the BIDS structure created by LaBGAScore_prep_mrs2bids:
%   > BIDS
%       > sub-01
%           > ses-01
%               > anat
%               > mrs
%                   > sub-01_ses-01_acq-[vox1]press_svs.SDAT
%                   > sub-01_ses-01_acq-[vox1]press_svs.SPAR
%                   > sub-01_ses-01_acq-[vox1]press_ref.SDAT
%                   > sub-01_ses-01_acq-[vox1]press_ref.SPAR
%                   [same 4 files for each voxel]
%
% 2. based on MRS BIDS proposal as is on 19/02/2023, retrieved via
%   https://docs.google.com/document/d/1pWCb02YNv5W-UZZja24fZrdXLm4X7knXMiZI7E2z7mY/edit#heading=h.ojx3uhh9wmeu
%   (Please keep in mind that final BIDS would require .nii.gz + .json files
%   for MRS data).
%
% 3. If you have a dataset where part of the subjects were scanned on
%   Philips and another part on GE (for example MR8 and PET/MR in LaBGAS
%   case), two different scripts need to be used to analyze those
%   subgroups, calling job files with suffix _Philips and _GE,
%   respectively, since the eddy current correction option opts.ECC.raw
%   needs to be set differently for both scanners. This script and
%   LaBGAScore_mrs_run_osprey_GE.m differ only in their option defaults.
%
% 4. which datasets are analyzed is decided by the jobfile alone (it skips
%   a subject/session missing the metabolite, reference or T1w file);
%   this script follows it
%
% 5. once we have implemented a fixed data structure for participants.tsv
%   and phenotype/ files, key variables such as group and age should be
%   added to the stat file, so Osprey can generate plots per group,
%   correlations with age, etc, in the overview tab. Join them by subject
%   (and session), never by row position
%
% See mrs/README.md for the whole chain.
%
% -------------------------------------------------------------------------
%
% based on script by Melina Hehl
%
% adapted to LaBGAS file organization and looped over voxels by Lukas Van Oudenhove
%
% included option to define scanner type and grab the correct jobfile
%
% date: KU Leuven, February, 2024
%
% -------------------------------------------------------------------------
%
% LaBGAScore_mrs_run_osprey_Philips.m                        v1.11
%
% last modified: 2026/11/30
%
%
%% SET OPTIONS & VARIABLES
% -------------------------------------------------------------------------

scanner = 'Philips';

study_prefix = 'moodbugs2';                     % prefix used for all scripts in this study, STUDY-SPECIFIC

results_suffix = '';                            % '' for one analysis per voxel; e.g. 'Prob_L1' to run analyses with different settings on the same voxel - set the same value in the matching jobfile

voxelnames = {'LINS';'RINS'};                   % cell array with voxel names IN THE SAME ORDER AS THEY WERE ACQUIRED! STUDY-SPECIFIC

acq_type = 'press';                             % type of MRS sequence (used in 'acq-' label as 'acq-[voxelname][acq_type]')

quant_method = 'TissCorrWaterScaled';           % quantification method used when writing results file, TissCorrWaterScaled can be considered the LaBGAS default, but to be discussed with Lukas (and Melina) per study!

nr_sess = 2;                                    % number of sessions in experiment


%% GET PATHS
% -------------------------------------------------------------------------

% STANDARD PATHS

eval([study_prefix '_prep_s0_define_directories']);

voxelnames = voxelnames(:);

if ~ismember(quant_method,{'TissCorrWaterScaled','tCr'})
    error('\nquant_method "%s" not recognized, use ''TissCorrWaterScaled'' or ''tCr''\n',quant_method);
end

derivrootdir = fullfile(rootdir,'derivatives');
    if ~exist(derivrootdir,'dir')
        error('\nderivatives subdataset "%s" does not exist, please create it using the "datalad create" command and preprocess your MRI data prior to proceeding\n', derivrootdir);
    end

secondleveldir = fullfile(rootdir,'secondlevel');
    if ~exist(secondleveldir,'dir')
        error('\nsecondlevel subdataset "%s" does not exist, please create it using the "datalad create" command prior to proceeding\n', secondleveldir);
    end


% MRS-SPECIFIC PATHS

derivospreydir = fullfile(derivrootdir,'osprey');
    if ~exist(derivospreydir,'dir')
        mkdir(derivospreydir);
    end

secondlevelmrsdir = fullfile(secondleveldir,'mrs');
    if ~exist(secondlevelmrsdir,'dir')
        mkdir(secondlevelmrsdir);
    end

if isempty(results_suffix)
    suffix_tag = '';
else
    suffix_tag = ['_' results_suffix];
end

% cd(fullfile(derivrootdir,'fmriprep')); LVO 2025-01-08: we no longer use fmriprep seg
%
% ! git annex unannex sub-*/anat/*res-2_label-*_probseg.nii.gz

cd(BIDSdir);

if nr_sess > 1

    ! git annex unannex sub-*/ses-*/anat/*_T1w.nii.gz

else

    ! git annex unannex sub-*/anat/*_T1w.nii.gz

end

cd(rootdir);


%% RUN ANALYSIS & EXPORT RESULTS TO EXCEL FILE
% -------------------------------------------------------------------------

for v = 1:numel(voxelnames)

% JOBFILE AND THE PATHS IT MUST DEFINE

    if nr_sess > 1
        jobname = [study_prefix '_mrs_s0_osprey_jobfile_' voxelnames{v} '_' scanner suffix_tag];
    else
        jobname = [study_prefix '_mrs_s0_osprey_single_sess_jobfile_' voxelnames{v} '_' scanner suffix_tag];
    end

    jobFileLocation = fullfile(codedir,'mrs',[jobname '.m']);
        if ~isfile(jobFileLocation)
            error('\njobfile %s not found\n',jobFileLocation);
        end

    dir_OspreyResults = fullfile(derivospreydir, voxelnames{v}, scanner, results_suffix);
    file_stat = fullfile(derivospreydir, voxelnames{v}, ['stat_' scanner suffix_tag '.csv']);


% LOAD JOB AND CHECK IT AGAINST THIS SCRIPT

    MRSCont = OspreyJob(jobFileLocation); % Generate MRS container

    if ~same_path(MRSCont.outputFolder, dir_OspreyResults)
        error('\njobfile %s writes to\n  %s\nbut this script expects\n  %s\nplease make rootdir, voxelname and results_suffix in the jobfile match this script\n', ...
            jobFileLocation, MRSCont.outputFolder, dir_OspreyResults);
    end

    if ~isfield(MRSCont,'file_stat') || ~same_path(MRSCont.file_stat, file_stat)
        error('\njobfile %s does not set file_stat to %s\nplease make rootdir, voxelname and results_suffix in the jobfile match this script\n', ...
            jobFileLocation, file_stat);
    end


% WRITE STAT FILE FROM THE FILES OSPREY LOADED

    files_loaded = MRSCont.files(:);
    table_stat = table();
    table_stat.subject = regexp(files_loaded, 'sub-[^_/\\]+', 'match', 'once');

    if nr_sess > 1
        sesstok = regexp(files_loaded, '_ses-(\d+)_', 'tokens', 'once');
        if any(cellfun(@isempty, sesstok))
            error('\nno ses-<number> label found in one or more files loaded by %s\n', jobFileLocation);
        end
        table_stat.session = cellfun(@(t) str2double(t{1}), sesstok);
    else
        table_stat.session = ones(height(table_stat),1);
    end

    if any(cellfun(@isempty, table_stat.subject))
        error('\nno sub-<label> found in one or more files loaded by %s\n', jobFileLocation);
    end

    writetable(table_stat, file_stat);

    % NOTE: once we have implemented a fixed data structure for
    % participants.tsv and phenotype/ files, key variables such as group and
    % age should be joined to table_stat here BY SUBJECT (and session), so
    % Osprey can generate plots per group, correlations with age, etc, in
    % the overview tab


% RUN ANALYSIS

    MRSCont = OspreyLoad(MRSCont); % Load data into MRS container
    MRSCont = OspreyProcess(MRSCont); % Process data
    MRSCont = OspreyFit(MRSCont); % Linear-combination modelling
    MRSCont = OspreyCoreg(MRSCont); % Coregistration module
    MRSCont = OspreySeg(MRSCont); % Segmentation module
    MRSCont = OspreyQuantify(MRSCont); % Quantification module
    MRSCont = OspreyOverview(MRSCont); % Create visualization


% PATHS TO OSPREY RESULTS TSV FILES

    path_subjects   = fullfile(dir_OspreyResults, 'subject_names_and_excluded.tsv');

    switch quant_method
        case 'tCr'
            path_quantify   = fullfile(dir_OspreyResults, 'QuantifyResults', 'A_tCr_Voxel_1_Basis_1.tsv');
        case 'TissCorrWaterScaled'
            path_quantify   = fullfile(dir_OspreyResults, 'QuantifyResults', 'A_TissCorrWaterScaled_Voxel_1_Basis_1.tsv');
    end

    path_QM         = fullfile(dir_OspreyResults, 'QM_processed_spectra.tsv');


% PATH TO XLS FILE

    secondlevelmrsvoxeldir = fullfile(secondlevelmrsdir,voxelnames{v});
        if ~exist(secondlevelmrsvoxeldir,'dir')
            mkdir(secondlevelmrsvoxeldir);
        end

    path_result = fullfile(secondlevelmrsvoxeldir, ['OspreyTestResults_' voxelnames{v} '_' scanner suffix_tag '.xlsx']);


% READ RESULTS TSV FILES

    results_subjects    = readtable(path_subjects, "FileType","delimitedtext");
    results_quantify    = readtable(path_quantify, "FileType","delimitedtext");
    results_QM          = readtable(path_QM, "FileType","delimitedtext");
    results_QM.Properties.VariableNames = "QC." + results_QM.Properties.VariableNames; % MH add term "QC" to the results of the quality control
    results_fractions   = MRSCont.seg.tables_Voxel_1;


% CHECK THAT THE TABLES ARE ALIGNED

    nrows = [height(results_subjects) height(results_QM) height(results_quantify) height(results_fractions)];
    if any(nrows ~= numel(files_loaded))
        error('\n%d datasets loaded, but the subject/QM/quantify/fraction tables have %d/%d/%d/%d rows - not writing %s\n', ...
            numel(files_loaded), nrows, path_result);
    end

    if ~isequal(cellstr(results_subjects.subject), table_stat.subject)
        error('\nsubjects in %s are not those of the files Osprey loaded, in the same order - not writing %s\n', ...
            path_subjects, path_result);
    end


% JOIN RESULTS TSV FILES AND WRITE TO EXCEL

    results_all = [results_subjects results_QM results_quantify results_fractions];
    results_all.QuantificationMethod = repmat(quant_method, size(results_all, 1), 1); % MH 2024-02-01
    writetable(results_all, path_result);

    clear jobname jobFileLocation dir_OspreyResults file_stat MRSCont files_loaded table_stat sesstok results_subjects results_quantify results_QM results_fractions results_all

end


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function tf = same_path(a,b)
% true if two paths point to the same location, after resolving symbolic
% links and relative parts

ca = char(java.io.File(a).getCanonicalPath());
cb = char(java.io.File(b).getCanonicalPath());
tf = strcmp(ca,cb);

end
