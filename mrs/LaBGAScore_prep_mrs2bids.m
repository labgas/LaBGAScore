%% LaBGAScore_prep_mrs2bids.m
%
%
% *USAGE*
%
% This script copies raw single-voxel MRS data (as exported from Philips or
% GE scanners and stored in the sourcedata subdataset under standard LaBGAS
% file organization) into the BIDS subdataset under BIDS-style names, more
% specifically
%
% 1. set the study-specific options: voxel names in acquisition order, the
%   sequence label, the number of sessions, and optionally series2use
%
% 2. define directories and read the subject list from sourcedata
%   NOTE: this script does NOT call <study_prefix>_prep_s0_define_directories,
%       because s0 errors unless sourcedata, BIDS and derivatives/fmriprep
%       hold the same subjects, which need not be true when MRS data are
%       converted; it defines what it needs itself, like
%       prep/LaBGAScore_prep_parrec2bids.m
%
% 3. for every subject (and session), find the MRS acquisitions in
%   sourcedata/sub-*/[ses-*/]mrs and assign them to voxels
%   NOTE: Philips: one acquisition = *_act.SDAT/.SPAR (water-suppressed)
%       plus the matching *_ref.SDAT/.SPAR (water reference); acquisitions
%       are ordered by series number (the 4 in ..._4_2_raw_act.SDAT),
%       compared as a number, so series 10 comes after series 9. The SPAR
%       scan_date cannot be used: it is the date and time the exam started,
%       the same for every series
%   NOTE: GE: one acquisition = one P*.7 file, which also holds the water
%       reference; acquisitions are ordered by P-file number, compared as a
%       number (GE P-file numbers wrap around to low numbers after the
%       highest one, so check the printed mapping if a session straddles that)
%   NOTE: acquisition k is assigned to voxelnames{k}, so voxelnames MUST be
%       in acquisition order; the mapping is printed for every session,
%       with series numbers only, since Philips file names contain the
%       participant's name
%   NOTE: a session whose number of acquisitions differs from the number of
%       voxels (e.g. a voxel that was acquired twice) is SKIPPED with a
%       warning listing its series and voxel positions, unless
%       series2use says which series to use; skipped sessions are
%       summarized at the end
%
% 4. copy the files to BIDS/sub-*/[ses-*/]mrs under BIDS-style names, with
%   upper-case extensions (.SDAT/.SPAR), which is what the Osprey jobfiles
%   look for
%   NOTE: existing BIDS files are never overwritten; a warning is given
%       when an existing file differs from the source file that would be
%       copied now
%
% Script should be run from the root directory of the superdataset, e.g.
% /data/proj_cfs, since rootdir is set to pwd.
%
% MRS sourcedata need to be in a separate subfolder 'mrs', for example
% (Philips data, single session)
% > sourcedata
%   > sub-01
%       > mrs
%           > [name]_WIP PRESS_PAR_4_2_raw_act.SDAT
%           > [name]_WIP PRESS_PAR_4_2_raw_act.SPAR
%           > [name]_WIP PRESS_PAR_4_2_raw_ref.SDAT
%           > [name]_WIP PRESS_PAR_4_2_raw_ref.SPAR
%           [same 4 files for each voxel]
%
% For a multisession study, put the mrs folder under sub-*/ses-01 etc.
%
%
% *OPTIONS*
%
% * voxelnames    cell array with voxel names, IN THE SAME ORDER AS THEY WERE
%                 ACQUIRED, default {'pACC'}, STUDY-SPECIFIC
%
% * acq_type      type of MRS sequence, used in the BIDS label as
%                 'acq-[voxelname][acq_type]', default 'press'
%
% * nr_sess       number of sessions in the experiment, default 1; with
%                 nr_sess > 1, session folders are ses-01, ses-02, ...
%
% * series2use    optional table with columns subject, session, voxel and
%                 series, saying which acquisition to use for a voxel in a
%                 session where the counts do not match; series is the
%                 Philips series number (the 4 in ..._4_2_raw_act.SDAT) or
%                 the GE P-file number; session is '' for single-session
%                 studies; default empty table, e.g.
%                 series2use = cell2table({'sub-01','ses-01','LINS',6; ...
%                     'sub-01','ses-01','RINS',5}, ...
%                     'VariableNames',{'subject','session','voxel','series'});
%
%
% *DEPENDENCIES*
%
% None beyond base Matlab (R2016b or later, for local functions in scripts)
%
%
% *NOTES*
%
% 1. example of the BIDS structure this script creates (Philips data, two
%   sessions):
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
%   GE data give one file per voxel: sub-01_ses-01_acq-[vox1]press.7
%
% 2. based on MRS BIDS proposal as is on 19/02/2023, retrieved via
%   https://docs.google.com/document/d/1pWCb02YNv5W-UZZja24fZrdXLm4X7knXMiZI7E2z7mY/edit#heading=h.ojx3uhh9wmeu
%   (Please keep in mind that final BIDS would require .nii.gz + .json files
%   for MRS data).
%
% 3. works with Philips and GE data, including mixed datasets with MR8
%   (Philips) and PET/MR (GE) data; a session holding both is skipped
%
% 4. PRIVACY: files are copied unchanged. Philips SPAR files hold the
%   participant's name and date of birth in plain text (patient_name,
%   patient_birth_date), and GE P-file headers hold similar fields.
%   De-identification (PhilipsDeIdentify/GEDeIdentify) was tried and turned
%   off because it caused errors in OspreyLoad. SPAR files are text, so
%   DataLad stores them in git rather than the annex: once saved and pushed
%   they cannot be removed from the remote without rewriting history.
%   Decide where BIDS/*/mrs may be pushed BEFORE the first datalad save.
%
% See mrs/README.md for how this script hands off to the Osprey scripts.
%
% -------------------------------------------------------------------------
%
% based on script by Melina Hehl
%
% adapted to LaBGAS file organization by Lukas Van Oudenhove
%
% adapted to work with both Philips and GE file formats by LVO
%
% debugged and added deidentification by LVO
%
% had to turn deidentification back off as it was causing errors in
% OspreyLoad
%
% date: KU Leuven, February, 2024
%
% -------------------------------------------------------------------------
%
% LaBGAScore_prep_mrs2bids.m                        v1.7
%
% last modified: 2026/11/30
%
%
%% SET OPTIONS
% -------------------------------------------------------------------------

voxelnames = {'pACC'};          % cell array with voxel names IN THE SAME ORDER AS THEY WERE ACQUIRED! STUDY-SPECIFIC

acq_type = 'press';             % type of MRS sequence (used in 'acq-' label as 'acq-[voxelname][acq_type]')

nr_sess = 1;                    % number of sessions in experiment

series2use = table();           % optional, see *OPTIONS* above; leave empty unless a session has more acquisitions than voxels


%% DEFINE DIRECTORIES AND READ SUBJECT LIST
% -------------------------------------------------------------------------

rootdir = pwd;
sourcedir = fullfile(rootdir,'sourcedata');
BIDSdir = fullfile(rootdir,'BIDS');

if ~isfolder(sourcedir) || ~isfolder(BIDSdir)
    error('\nsourcedata and/or BIDS directory not found in %s - please run this script from the root directory of the superdataset\n',rootdir);
end

voxelnames = voxelnames(:);
nr_vox = numel(voxelnames);

sourcelist = dir(fullfile(sourcedir,'sub-*'));
sourcelist = sourcelist([sourcelist.isdir]);

if isempty(sourcelist)
    error('\nno sub-* directories found in %s\n',sourcedir);
end

if nr_sess == 1
    sessids = {''};
else
    sessids = arrayfun(@(s) sprintf('ses-%02d',s), 1:nr_sess, 'UniformOutput', false);
end

if ~isempty(series2use)
    series2use.subject = cellstr(series2use.subject);
    series2use.session = cellstr(series2use.session);
    series2use.voxel = cellstr(series2use.voxel);
end

skipped = cell(0,3); % subject, session, reason
conflicts = 0;      % existing BIDS files that differ from their source


%% FIND ACQUISITIONS, ASSIGN THEM TO VOXELS, AND COPY TO BIDS
% -------------------------------------------------------------------------

for sub = 1:numel(sourcelist)

    subjid = sourcelist(sub).name;

    for sess = 1:numel(sessids)

        sessid = sessids{sess};
        if isempty(sessid)
            label = subjid;
            BIDSprefix = subjid;
        else
            label = [subjid ', ' sessid];
            BIDSprefix = [subjid '_' sessid];
        end
        mrs_sourcedir = fullfile(sourcedir,subjid,sessid,'mrs');
        mrs_BIDSdir = fullfile(BIDSdir,subjid,sessid,'mrs');

        if ~isfolder(mrs_sourcedir)
            warning('\nno mrs sourcedata directory %s found, skipping %s\n',mrs_sourcedir,label);
            skipped(end+1,:) = {subjid, sessid, 'no mrs sourcedata directory'}; %#ok<SAGROW>
            continue
        end

        % FIND ACQUISITIONS

        acqs = find_philips_acquisitions(mrs_sourcedir);
        vendor = 'Philips';
        pfiles = dir(fullfile(mrs_sourcedir,'P*.7'));

        if ~isempty(pfiles)
            if ~isempty(acqs)
                warning('\nboth Philips and GE MRS files found in %s, skipping %s\n',mrs_sourcedir,label);
                skipped(end+1,:) = {subjid, sessid, 'both Philips and GE files'}; %#ok<SAGROW>
                continue
            end
            acqs = find_ge_acquisitions(pfiles);
            vendor = 'GE';
        end

        if isempty(acqs)
            warning('\nno MRS sourcedata files found in %s, skipping %s\n',mrs_sourcedir,label);
            skipped(end+1,:) = {subjid, sessid, 'no MRS files'}; %#ok<SAGROW>
            continue
        end

        if any(~[acqs.complete])
            warning('\nincomplete %s acquisition(s) in %s (series %s): each needs act and ref, SDAT and SPAR - skipping %s\n', ...
                vendor, mrs_sourcedir, num2str([acqs(~[acqs.complete]).series]), label);
            skipped(end+1,:) = {subjid, sessid, 'incomplete acquisition'}; %#ok<SAGROW>
            continue
        end

        % ASSIGN ACQUISITIONS TO VOXELS

        if ~isempty(series2use)
            override = series2use(strcmp(series2use.subject,subjid) & strcmp(series2use.session,sessid),:);
        else
            override = table();
        end

        if ~isempty(override)
            sel = zeros(nr_vox,1);
            for m = 1:nr_vox
                row = strcmp(override.voxel,voxelnames{m});
                if sum(row) ~= 1
                    error('\nseries2use has %d rows for %s, voxel %s - it needs exactly one for every voxel\n',sum(row),label,voxelnames{m});
                end
                hit = find([acqs.series] == override.series(row));
                if numel(hit) ~= 1
                    error('\nseries2use names series %d for %s, voxel %s, but %s has %d acquisitions with that series number\n', ...
                        override.series(row),label,voxelnames{m},mrs_sourcedir,numel(hit));
                end
                sel(m) = hit;
            end
            fprintf('\n%s: voxels assigned by series2use\n',label);
        elseif numel(acqs) == nr_vox
            sel = (1:nr_vox)';
        else
            warning('\n%s has %d %s acquisitions for %d voxels - skipping; add rows to series2use to say which to use\n%s', ...
                label, numel(acqs), vendor, nr_vox, describe_acquisitions(acqs));
            skipped(end+1,:) = {subjid, sessid, sprintf('%d acquisitions for %d voxels',numel(acqs),nr_vox)}; %#ok<SAGROW>
            continue
        end

        % COPY TO BIDS

        if ~isfolder(fullfile(BIDSdir,subjid))
            warning('\nno subject directory found in BIDS dataset for %s, creating it, but please check the BIDS conversion of the other modalities for this subject\n',subjid);
        end
        if ~isfolder(mrs_BIDSdir)
            mkdir(mrs_BIDSdir);
        end

        fprintf('\n%s (%s):\n',label,vendor);

        for m = 1:nr_vox

            acq = acqs(sel(m));
            BIDSbase = sprintf('%s_acq-%s%s',BIDSprefix,voxelnames{m},acq_type);
            fprintf('  %-8s <- series %d\n',voxelnames{m},acq.series);

            switch vendor
                case 'Philips'
                    conflicts = conflicts + copy_if_new(acq.act_sdat, fullfile(mrs_BIDSdir,[BIDSbase '_svs.SDAT']));
                    conflicts = conflicts + copy_if_new(acq.act_spar, fullfile(mrs_BIDSdir,[BIDSbase '_svs.SPAR']));
                    conflicts = conflicts + copy_if_new(acq.ref_sdat, fullfile(mrs_BIDSdir,[BIDSbase '_ref.SDAT']));
                    conflicts = conflicts + copy_if_new(acq.ref_spar, fullfile(mrs_BIDSdir,[BIDSbase '_ref.SPAR']));
                case 'GE'
                    conflicts = conflicts + copy_if_new(acq.pfile, fullfile(mrs_BIDSdir,[BIDSbase '.7']));
            end

        end

    end % for loop sessions

end % for loop subjects


%% SUMMARY
% -------------------------------------------------------------------------

if conflicts > 0
    warning('\n%d existing BIDS file(s) differ from the source file assigned to them now and were NOT overwritten - see the warnings above\n',conflicts);
end

if isempty(skipped)
    fprintf('\nall subjects/sessions converted\n');
else
    fprintf('\n%d subject(s)/session(s) skipped:\n',size(skipped,1));
    disp(cell2table(skipped,'VariableNames',{'subject','session','reason'}));
end


%% LOCAL FUNCTIONS
% -------------------------------------------------------------------------

function acqs = find_philips_acquisitions(mrsdir)
% one acquisition per *_act.SDAT/.SPAR base name, with its matching *_ref
% pair; extensions matched case-insensitively; sorted by series number (then
% subseries number) as numbers

acqs = struct('series',{},'subseries',{},'offsets',{},'complete',{}, ...
    'act_sdat',{},'act_spar',{},'ref_sdat',{},'ref_spar',{});

files = dir(fullfile(mrsdir,'*'));
files = files(~[files.isdir]);
names = {files.name};
[~,bases,exts] = cellfun(@fileparts, names, 'UniformOutput', false);
isphil = ismember(upper(exts),{'.SDAT','.SPAR'});
actbases = unique(bases(isphil & endsWith(bases,'_act')));

for k = 1:numel(actbases)
    refbase = [actbases{k}(1:end-4) '_ref'];
    a.act_sdat = pick(mrsdir,names,bases,exts,actbases{k},'.SDAT');
    a.act_spar = pick(mrsdir,names,bases,exts,actbases{k},'.SPAR');
    a.ref_sdat = pick(mrsdir,names,bases,exts,refbase,'.SDAT');
    a.ref_spar = pick(mrsdir,names,bases,exts,refbase,'.SPAR');
    a.complete = all(~cellfun(@isempty,{a.act_sdat,a.act_spar,a.ref_sdat,a.ref_spar}));
    tok = regexp(actbases{k},'_(\d+)_(\d+)_raw_act$','tokens','once');
    if isempty(tok)
        a.series = NaN;
        a.subseries = NaN;
    else
        a.series = str2double(tok{1});
        a.subseries = str2double(tok{2});
    end
    a.offsets = [NaN NaN NaN];
    if ~isempty(a.act_spar)
        a.offsets = str2double(read_spar_fields(a.act_spar,{'lr_off_center','ap_off_center','cc_off_center'}));
    end
    acqs(end+1) = orderfields(a,acqs); %#ok<AGROW>
end

if numel(acqs) > 1
    if any(isnan([acqs.series]))
        error('\nPhilips file name(s) in %s do not end in _<series>_<subseries>_raw_act - cannot establish acquisition order\n',mrsdir);
    end
    [~,order] = sortrows([[acqs.series]' [acqs.subseries]']);
    acqs = acqs(order);
end

end


function f = pick(mrsdir,names,bases,exts,base,ext)
% full path of the file with this base name and extension (any case), or ''

hit = strcmp(bases,base) & strcmpi(exts,ext);
if sum(hit) == 1
    f = fullfile(mrsdir,names{hit});
else
    f = '';
end

end


function acqs = find_ge_acquisitions(pfiles)
% one acquisition per P*.7 file, sorted by P-file number as a number

acqs = struct('series',{},'subseries',{},'offsets',{},'complete',{},'pfile',{});

for k = 1:numel(pfiles)
    a.series = sscanf(pfiles(k).name,'P%d.7');
    if isempty(a.series)
        a.series = NaN;
    end
    a.subseries = NaN;
    a.offsets = [NaN NaN NaN];
    a.complete = true;
    a.pfile = fullfile(pfiles(k).folder,pfiles(k).name);
    acqs(end+1) = a; %#ok<AGROW>
end

if any(isnan([acqs.series])) && numel(acqs) > 1
    error('\nGE P-file name(s) in %s do not match P<number>.7 - cannot establish acquisition order\n',pfiles(1).folder);
end

[~,order] = sort([acqs.series]);
acqs = acqs(order);

end


function vals = read_spar_fields(sparfile,fields)
% values of the named fields in a Philips SPAR file, as text ('' if absent);
% reads only the requested fields

txt = fileread(sparfile);
vals = cell(size(fields));
for k = 1:numel(fields)
    tok = regexp(txt,['(?m)^\s*' fields{k} '\s*:\s*"?([^"\r\n]*?)"?\s*$'],'tokens','once');
    if isempty(tok)
        vals{k} = '';
    else
        vals{k} = strtrim(tok{1});
    end
end

end


function s = describe_acquisitions(acqs)
% series and voxel position of each acquisition, for warnings

s = '';
for k = 1:numel(acqs)
    s = [s sprintf('  series %d: offset lr/ap/cc = %.1f/%.1f/%.1f mm\n', ...
        acqs(k).series, acqs(k).offsets)]; %#ok<AGROW>
end

end


function differs = copy_if_new(src,dest)
% copy src to dest unless dest exists; warn (and return true) if an existing
% dest differs from src, or is an annex symlink without local content

if java.nio.file.Files.isSymbolicLink(java.io.File(dest).toPath()) && ~isfile(dest)
    [~,n,e] = fileparts(dest);
    warning('\n%s already exists in BIDS as an annex symlink without local content - NOT overwritten, please check\n',[n e]);
    differs = true;
    return
end

differs = false;

if ~isfile(dest)
    copyfile(src,dest);
    return
end

fid = fopen(src,'r'); a = fread(fid,Inf,'*uint8'); fclose(fid);
fid = fopen(dest,'r'); b = fread(fid,Inf,'*uint8'); fclose(fid);

differs = ~isequal(a,b);

if differs
    [~,n,e] = fileparts(dest);
    warning('\n%s already exists in BIDS and differs from the source file assigned to it now - NOT overwritten, please check\n',[n e]);
end

end
