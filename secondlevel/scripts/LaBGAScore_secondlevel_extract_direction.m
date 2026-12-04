%% LaBGAScore_secondlevel_extract_direction.m
%
%
% *USAGE*
%
% The single-session counterpart of LaBGAScore_secondlevel_extractclusters_sessions
% and LaBGAScore_secondlevel_extractparcels_sessions. For ONE contrast (or
% condition) of a between-subject GLM it extracts each subject's value in
% every unit that the GLM reported -
%
%   clusters  surviving the voxel-wise GLM (c2a region objects, or rebuilt
%             from the saved t map when c2a did not store them)
%   parcels   surviving the parcel-wise GLM
%   ROIs      the a priori ROIs of the roi prep_3a run (all of them)
%
% - and answers the question a group difference alone cannot: is it a
% difference in ACTIVATION or in DEACTIVATION? A positive group effect
% (patients > controls) can mean stronger activation in patients, but
% equally LESS DEACTIVATION in patients, or a crossover. The GLM's beta
% cannot tell these apart; the per-group means against 0 can.
%
% For each unit it reports the mean of each group, a one-sample t-test of
% each group's mean against 0, and a plain-language direction label. With
% G the group with the HIGHER code (patients, coded +1) and R the other
% (controls, -1), and "> 0" / "< 0" meaning p < alpha_zero:
%
%   both > 0          stronger / weaker activation in G
%   both < 0          less / stronger deactivation in G
%   only G > 0        activation in G only
%   only R > 0        activation in R only
%   only G < 0        deactivation in G only
%   only R < 0        deactivation in R only
%   R < 0, G > 0      crossover: deactivation in R, activation in G
%   R > 0, G < 0      crossover: activation in R, deactivation in G
%   neither           neither group differs from 0
%
% so the label always reads from the side of the group of interest, as
% "stronger activation in patients" in a paper does. For a one-sample
% (intercept-only) design the label is simply activation / deactivation /
% not different from 0.
%
% Run it after the prep_3a run(s) whose results it reads, and for clusters
% after c2a as well if you want c2a's own region objects (the voxel-wise
% branch falls back to rebuilding the clusters from the saved t map, with
% the same threshold and extent c2a uses, when they are not in the file).
%
% Written to make the vmPFC check in DISCOVERIE paper 1 (model_2h,
% 2026-12-02) repeatable: "stronger stress-induced activation in IBS" in
% the vmPFC was in fact less deactivation (HC -0.89, IBS -0.26, both
% p < .001).
%
%
% *OPTIONS*
%
% * do_cluster / do_parcel / do_roi    which units to extract, default all true
% * cluster_type                       'fdr' | 'unc' | 'tfce_fdr' | 'tfce_fwe'
% * parcel_type                        'fdr' | 'unc' | 'Bayes'
% * contrast_idx                       index in DAT.contrastnames (or DAT.conditions)
% * regressor_name                     the GLM regressor whose effect is inspected:
%                                      'group' (default), the name of another
%                                      2-level regressor in a custom design, or
%                                      'intercept' for a one-sample design
% * group_labels                       {label of the higher code, label of the lower
%                                      code}; default from DAT.BETWEENPERSON.groupnames
%                                      for 'group' (CANlab convention: groupnames{1}
%                                      is coded +1), otherwise generic
% * alpha_zero                         alpha of the per-group test against 0, default .05
% * mygroupnamefield                   'conditions' or 'contrasts', must match prep_3a
% * results_suffix_vox / _parcel / _roi   results_suffix of each prep_3a run
% * contrast_objects_tag               must match the voxel-wise prep_3a run
% * subject_filter                     must match the prep_3a run(s), same format
% * design_covs                        custom designs only: covs2use of the prep_3a
%                                      run, so rows with a missing covariate are dropped
%                                      as prep_3a drops them
% * dosave                             write the tables to resultsdir as .csv, default true
%
% Thresholds for rebuilding clusters (q_threshold_glm, p_threshold_glm,
% k_threshold_glm) and the atlas used to label them (atlasname_glm) are read
% from the workspace, as set by a2_set_default_options.
%
%
% *OUTPUT*
%
% * values_cluster / values_parcel / values_roi
%       one row per subject (PPID, the regressor, then one column per unit)
% * direction_cluster / direction_parcel / direction_roi
%       one row per unit: label, size, peak or centre, the GLM statistic,
%       per-group mean, SD, t and p against 0, and the direction label
%
% All six are also written to resultsdir as .csv.
%
%
% *NOTES*
%
% 1. THE PER-GROUP TESTS ARE DESCRIPTIVE. The units were selected on the
%    group difference, so the per-group means are not an independent test
%    of anything; they say which way the selected difference runs. Report
%    them as such, uncorrected, beside the corrected GLM result.
%
% 2. THE MEANS ARE RAW, NOT COVARIATE-ADJUSTED. They are the extracted
%    values the GLM was fitted on (the same data object, picked by
%    myscaling_glm and contrast_objects_tag), averaged per group. With
%    nuisance covariates in the design they can differ slightly from the
%    model-based group estimates; the direction rarely does.
%
% 3. ROW ALIGNMENT IS CHECKED, NOT ASSUMED. The regressor is rebuilt from
%    DAT with subject_filter and design_covs applied, then compared value by
%    value with the X matrix the voxel-wise fit saved, and the row counts of
%    the parcel and ROI results are checked against it. A mismatch is an
%    error: it means subject_filter or design_covs differs from the prep_3a
%    run, and every per-group mean would be computed on the wrong rows.
%    As a second check, the regressor's OLS beta on the extracted values is
%    compared with the fitted betas averaged over each unit. They are equal
%    for an OLS fit and close for a robust one (dorobust): the script
%    prints their correlation and any unit where the sign differs.
%
% 4. THE CLUSTER TRAPS of the _sessions script apply here too, and are
%    handled the same way: @region/extract_data rather than
%    @fmri_data/extract_roi_averages; region() with its default
%    'contiguous_regions'; and region_objs_tfce_corr holding only the
%    correction named by tfce_correction.
%
% 5. c2a DOES NOT ALWAYS LEAVE ITS REGIONS IN THE FILE. It appends them to
%    regression_stats_and_maps_*.mat, but a later prep_3a rerun rewrites
%    that file without them (DISCOVERIE model_2h, 2026-12). The fdr and unc
%    branches then rebuild the clusters from the saved t map exactly as c2a
%    does: threshold(t, q, 'fdr', 'k', k), region(), drop clusters below k,
%    label with the atlas. The source used is printed.
%
%
% *DEPENDENCIES*
%
% CanlabCore (@region/extract_data, region, threshold,
% autolabel_regions_using_atlas, load_atlas, downsample_parcellation,
% printhdr). Requires myscaling_glm (and for rebuilding clusters
% q_threshold_glm / p_threshold_glm / k_threshold_glm / atlasname_glm, for
% parcels atlasname_glm / atlas_granularity) in the workspace, normally via
% a2_set_default_options.m / a_set_up_paths_always_run_first, and the .mat
% result files of prep_3 / prep_3a (and c2a).
%
% -------------------------------------------------------------------------
%
% author: Lukas Van Oudenhove
%
% date:   KU Leuven, December 2026
%
% -------------------------------------------------------------------------
%
% LaBGAScore_secondlevel_extract_direction.m          v1.2
%
% v1.2 (2026-12-04): fix - the cluster branch used an undefined 'raw' for
% the label column (left over from v1.0), so every cluster run since v1.1
% errored; labels now come from LaBGAScore_cluster_key's key table. Run on
% DISCOVERIE model_2h (11 FDR clusters, = c2a's region tables).
%
% v1.1 (2026-12-03): cluster columns named r<region_index>_<label>
% (LaBGAScore_cluster_key), matching c2a's printed tables; c2a region
% objects read from c2a_regions_<results file> (c2a v8.6), with fallback.
%
% last modified: 2026/12/04


%% ========================================================================
% 0. USER SETTINGS - EDIT THESE
% =========================================================================

clear values_cluster values_parcel values_roi direction_cluster direction_parcel direction_roi
clear regs col_idx keyword keep xr

% CHOOSE UNITS AND THRESHOLDS

do_cluster = true;
    cluster_type = 'fdr';              % 'fdr' | 'unc' | 'tfce_fdr' | 'tfce_fwe'
do_parcel  = true;
    parcel_type  = 'fdr';              % 'fdr' | 'unc' | 'Bayes'
do_roi     = true;
dosave     = true;

% INPUT DIRECTORIES

LaBGAScore_prep_s0_define_directories;
a_set_up_paths_always_run_first;
load(fullfile(resultsdir,'image_names_and_setup.mat'));

% CONTRAST AND REGRESSOR

contrast_idx   = 1;                    % index in DAT.contrastnames (or DAT.conditions)
regressor_name = 'group';              % 'group' | other 2-level regressor | 'intercept'
group_labels   = {};                   % {higher code, lower code}, e.g. {'patient','control'}; {} = from DAT
alpha_zero     = .05;                  % per-group test against 0 (descriptive, see note 1)

% MUST MATCH THE prep_3a RUN(S)

mygroupnamefield      = 'contrasts';
results_suffix_vox    = '';            % e.g. 'vox_gm'
results_suffix_parcel = '';            % e.g. 'parc_gm'
results_suffix_roi    = '';            % e.g. 'vox_gm'
contrast_objects_tag  = '';            % e.g. '_nocombat'
subject_filter        = {};            % e.g. { {'num_center', 0} }
design_covs           = {};            % custom designs: covs2use of prep_3a

switch myscaling_glm

    case 'raw'
        scaling_string = 'no_scaling';
        if strcmp(mygroupnamefield,'contrasts')
            dataobj_name = 'DATA_OBJ_CON';    dataobj_file = ['contrast_data_objects' contrast_objects_tag '.mat'];
        else
            dataobj_name = 'DATA_OBJ';        dataobj_file = 'data_objects.mat';
        end

    case 'scaled'
        scaling_string = 'scaling_z_score_conditions';
        if strcmp(mygroupnamefield,'contrasts')
            dataobj_name = 'DATA_OBJ_CONsc';  dataobj_file = ['contrast_data_objects' contrast_objects_tag '.mat'];
        else
            dataobj_name = 'DATA_OBJsc';      dataobj_file = 'data_objects_scaled.mat';
        end

    case 'scaled_contrasts'
        if ~strcmp(mygroupnamefield,'contrasts')
            error('myscaling_glm "scaled_contrasts" requires mygroupnamefield = ''contrasts''.');
        end
        scaling_string = 'scaling_l2norm_contrasts';
        dataobj_name = 'DATA_OBJ_CONscc';     dataobj_file = ['contrast_data_objects' contrast_objects_tag '.mat'];

    otherwise
        error(['Invalid option "%s" in myscaling_glm (a2_set_default_options): ' ...
               'choose "raw", "scaled" or "scaled_contrasts".'], myscaling_glm);

end

switch mygroupnamefield
    case 'contrasts',  con_name = DAT.contrastnames{contrast_idx};
    case 'conditions', con_name = DAT.conditions{contrast_idx};
    otherwise, error('mygroupnamefield must be ''contrasts'' or ''conditions''.');
end
con_tag = matlab.lang.makeValidName(con_name);

fprintf('\n%s #%d "%s"; scaling %s -> values from %s in %s\n\n', ...
        mygroupnamefield(1:end-1), contrast_idx, con_name, myscaling_glm, dataobj_name, dataobj_file);


%% ========================================================================
% 1. REGRESSOR, SUBJECTS AND GROUP LABELS
% =========================================================================

fprintf('\n\n'); printhdr('REGRESSOR AND SUBJECTS'); fprintf('\n\n');

BP = DAT.BETWEENPERSON;
tbl = table();
if isfield(BP, mygroupnamefield) && numel(BP.(mygroupnamefield)) >= contrast_idx
    tbl = BP.(mygroupnamefield){contrast_idx};
end

if ~isempty(tbl)
    n_all = height(tbl);
elseif isfield(BP,'group') && ~isempty(BP.group)
    n_all = numel(BP.group);
else
    im = DAT.imgs{1}; if ischar(im), im = cellstr(im); end
    n_all = numel(im);
end

% subject_filter, exactly as prep_3a applies it (columns of {1})
keep = true(n_all,1);
if ~isempty(subject_filter)
    tbl_sf = BP.(mygroupnamefield){1};
    for sf = 1:numel(subject_filter)
        col = subject_filter{sf}{1};
        if ~ismember(col, tbl_sf.Properties.VariableNames)
            error('subject_filter names ''%s'', which is not a column of DAT.BETWEENPERSON.%s{1}.', ...
                  col, mygroupnamefield);
        end
        keep = keep & ismember(double(tbl_sf.(col)), subject_filter{sf}{2});
    end
    fprintf('subject_filter keeps %d of %d subjects\n', sum(keep), n_all);
end

is_onesample = any(strcmpi(regressor_name, {'intercept','onesample',''}));

if is_onesample

    xr = ones(n_all,1);
    fprintf('one-sample design: means are tested against 0 in the whole sample\n');

else

    if ~isempty(tbl) && ismember(regressor_name, tbl.Properties.VariableNames)
        xr = double(tbl.(regressor_name));
    elseif strcmp(regressor_name,'group') && isfield(BP,'group') && ~isempty(BP.group)
        xr = double(BP.group(:));
    else
        error(['Regressor "%s" is neither a column of DAT.BETWEENPERSON.%s{%d} nor ' ...
               'DAT.BETWEENPERSON.group.'], regressor_name, mygroupnamefield, contrast_idx);
    end

    % rows prep_3a drops for a missing value in a design column (custom designs)
    nan_cols = intersect(unique([{regressor_name}, design_covs]), tbl.Properties.VariableNames);
    if ~isempty(nan_cols)
        nanrow = any(isnan(double(tbl{:, nan_cols})), 2);
    else
        nanrow = isnan(xr);
    end
    if any(nanrow & keep)
        fprintf('dropping %d subject(s) with a missing value in %s, as prep_3a does\n', ...
                sum(nanrow & keep), strjoin(nan_cols, ', '));
    end
    keep = keep & ~nanrow;

    lev = unique(xr(keep));
    if numel(lev) ~= 2
        error(['Regressor "%s" has %d distinct values. This script handles a 2-level group ' ...
               'regressor or a one-sample design (regressor_name = ''intercept''); a continuous ' ...
               'regressor has no groups to average.'], regressor_name, numel(lev));
    end
    code_hi = max(lev); code_lo = min(lev);

    if isempty(group_labels)
        if strcmp(regressor_name,'group') && isfield(BP,'groupnames') && numel(BP.groupnames) == 2
            group_labels = BP.groupnames;      % CANlab convention: groupnames{1} is the higher code
            src_lab = 'DAT.BETWEENPERSON.groupnames (groupnames{1} = higher code)';
        else
            group_labels = {sprintf('%s_%g', regressor_name, code_hi), sprintf('%s_%g', regressor_name, code_lo)};
            src_lab = 'generic';
        end
    else
        src_lab = 'group_labels';
    end
    fprintf('group coding (%s): %+g = %s, %+g = %s\n', src_lab, code_hi, group_labels{1}, code_lo, group_labels{2});
    if isfield(BP,'group_descrip') && ~isempty(BP.group_descrip)
        fprintf('  check against DAT.BETWEENPERSON.group_descrip: "%s"\n', BP.group_descrip);
    end

end

xr = xr(keep);
n  = numel(xr);

% subject IDs from the condition image paths, never printed
im = DAT.imgs{1}; if ischar(im), im = cellstr(im); end
PPID = regexp(im(:), 'sub-[A-Za-z0-9]+', 'match', 'once');
if numel(PPID) ~= n_all || any(cellfun(@isempty, PPID))
    PPID = arrayfun(@(i) sprintf('row_%03d', i), (1:n_all)', 'UniformOutput', false);
end
PPID = PPID(keep);

if ~is_onesample
    fprintf('%d subjects: %d %s, %d %s\n', n, sum(xr==code_hi), group_labels{1}, sum(xr==code_lo), group_labels{2});
else
    fprintf('%d subjects\n', n);
end

% columns of the subject-level tables
Tsub = table(PPID, xr, 'VariableNames', {'PPID', matlab.lang.makeValidName(regressor_name)});
if is_onesample, Tsub.(Tsub.Properties.VariableNames{2}) = []; end

values_cluster = table(); direction_cluster = table();
values_parcel  = table(); direction_parcel  = table();
values_roi     = table(); direction_roi     = table();


%% ========================================================================
% 2. CLUSTERS (VOXEL-WISE GLM)
% =========================================================================

if do_cluster

    fprintf('\n\n'); printhdr('CLUSTERS'); fprintf('\n\n');

    f_reg = fullfile(resultsdir, ['regression_stats_and_maps_', mygroupnamefield, '_', ...
                                  scaling_string, '_', results_suffix_vox, '.mat']);

    if ~exist(f_reg,'file')
        warning('No voxel-wise results at %s. Skipping clusters; check results_suffix_vox.', f_reg);
    else

        fprintf('reading %s\n', f_reg);
        % c2a's region objects and TFCE images: c2a_regions_<results file> since
        % c2a v8.6, the results file itself before (deleted there by any later
        % prep_3a run). If neither holds them, fdr/unc are rebuilt below.
        [f_regobj, reg_how] = LaBGAScore_c2a_region_file(f_reg);
        fprintf('region objects: %s (%s)\n', f_regobj, reg_how);
        if strcmp(reg_how, 'missing'), V = struct('name', {}); else, V = whos('-file', f_regobj); end
        have = @(nm) any(strcmp({V.name}, nm));

        Q  = load(f_reg, 'regression_stats_results');
        rs = Q.regression_stats_results{contrast_idx};
        vn = rs.variable_names;
        if is_onesample
            j = find(strcmpi(vn, 'intercept'), 1);
        else
            j = find(strcmp(vn, regressor_name), 1);
        end
        if isempty(j)
            error('Regressor "%s" is not in the fit (variable_names: %s).', regressor_name, strjoin(vn, ', '));
        end

        % Row alignment check 1 (note 3): the fit's own X
        if size(rs.X,1) ~= n
            error(['The voxel-wise fit has %d rows but the design rebuilt from DAT has %d. ' ...
                   'Set subject_filter and design_covs as in the prep_3a run.'], size(rs.X,1), n);
        end
        if ~is_onesample
            xf = double(rs.X(:,j));
            if max(abs(xf - xr)) > 1e-8 && abs(corr(xf, xr)) < 1 - 1e-8
                error(['The regressor in the fit does not match the one rebuilt from DAT row by row. ' ...
                       'Set subject_filter and design_covs as in the prep_3a run.']);
            end
            fprintf('row alignment: the fit''s "%s" column matches DAT row by row\n', regressor_name);
        end

        % Load or rebuild the clusters
        regs = []; src = '';
        atlas_for_labels = '';
        if exist('atlasname_glm','var'), atlas_for_labels = atlasname_glm; end
        switch lower(cluster_type)

            case {'fdr','unc'}
                vname = ['region_objs_' lower(cluster_type)];
                if have(vname)
                    Q2 = load(f_regobj, vname);
                    regs = Q2.(vname){contrast_idx};
                    if iscell(regs), regs = regs{j}; end
                    src = sprintf('%s saved by c2a', vname);
                else
                    if ~exist('k_threshold_glm','var'), k_threshold_glm = 0; end
                    tj = get_wh_image(rs.t, j);
                    if strcmpi(cluster_type,'fdr')
                        if ~exist('q_threshold_glm','var'), q_threshold_glm = .05; end
                        tj = threshold(tj, q_threshold_glm, 'fdr', 'k', k_threshold_glm);
                        src = sprintf('rebuilt from the saved t map (FDR q < %g, k >= %d), c2a regions not in file', q_threshold_glm, k_threshold_glm);
                    else
                        if ~exist('p_threshold_glm','var'), p_threshold_glm = .005; end
                        tj = threshold(tj, p_threshold_glm, 'unc', 'k', k_threshold_glm);
                        src = sprintf('rebuilt from the saved t map (p < %g unc., k >= %d), c2a regions not in file', p_threshold_glm, k_threshold_glm);
                    end
                    regs = region(tj);                        % default 'contiguous_regions' (trap 2)
                    if ~isempty(regs)
                        regs(cat(1, regs.numVox) < k_threshold_glm) = [];
                    end
                    regs = label_regions(regs, atlas_for_labels);
                end

            case {'tfce_fdr','tfce_fwe'}
                want = extractAfter(lower(cluster_type), 'tfce_');
                if ~have('tfce_correction')
                    error('No TFCE results in %s (c2a without TFCE, or dotfce false in prep_3a).', f_reg);
                end
                Q2 = load(f_regobj, 'tfce_correction');
                stored = lower(strtrim(Q2.tfce_correction));
                if strcmp(stored, want)
                    Q3 = load(f_regobj, 'region_objs_tfce_corr');
                    regs = Q3.region_objs_tfce_corr{contrast_idx};
                    if iscell(regs), regs = regs{min(j, numel(regs))}; end
                    src = sprintf('region_objs_tfce_corr (tfce_correction = %s)', stored);
                else
                    imgs_var = sprintf('tfce_stat_imgs_thr_%s', want);       % trap 3
                    if ~have(imgs_var)
                        error('Stored TFCE regions are %s and %s is not in the file; rerun c2a with tfce_correction = ''%s''.', ...
                              upper(stored), imgs_var, want);
                    end
                    Q3  = load(f_regobj, imgs_var);
                    img = Q3.(imgs_var){contrast_idx};
                    if iscell(img), img = img{min(j, numel(img))}; end
                    if ~isempty(img)
                        if size(img.dat,2) > 1, img = get_wh_image(img, j); end
                        regs = label_regions(region(img), atlas_for_labels);
                    end
                    src = sprintf('%s (rebuilt, contiguous regions)', imgs_var);
                end

            otherwise
                error('Invalid cluster_type "%s": choose fdr, unc, tfce_fdr or tfce_fwe.', cluster_type);
        end

        n_clu = numel(regs);
        fprintf('source: %s\n%d cluster(s) for regressor "%s"\n\n', src, n_clu, vn{j});

        if n_clu == 0
            fprintf('Nothing survives; no cluster table. That is a result, not a failure.\n');
        else

            D = load(fullfile(resultsdir, dataobj_file), dataobj_name);
            obj = D.(dataobj_name){contrast_idx};
            if size(obj.dat,2) == n_all && n < n_all
                obj = get_wh_image(obj, find(keep));
            end
            if size(obj.dat,2) ~= n
                error('%s{%d} has %d images; the design has %d rows.', dataobj_name, contrast_idx, size(obj.dat,2), n);
            end

            ex = extract_data(regs, obj);                          % trap 1
            vals = nan(n, n_clu);
            for k = 1:n_clu
                if isempty(ex(k).dat), error('Cluster %d extracted no data.', k); end
                vals(:,k) = ex(k).dat(:);
            end

            % r<index>_<label>: <index> = region_index in c2a's printed tables
            % when the regions are c2a's own (see LaBGAScore_cluster_key)
            [names, ckey] = LaBGAScore_cluster_key(regs);

            % Row alignment check 2 (note 3): OLS beta vs fitted betas over each cluster
            bex = extract_data(regs, get_wh_image(rs.betas, j));
            bfit = arrayfun(@(r) mean(r.dat), bex(:));
            Xf = double(rs.X);
            if size(Xf,2) < numel(vn), Xf = [Xf, ones(n,1)]; end     % intercept added by regress
            bols = Xf \ vals;  bols = bols(j,:)';
            report_beta_check('clusters', bols, bfit, rs);

            % geometry and GLM statistic
            info = table();
            info.unit      = names(:);
            info.label     = ckey.label;
            info.nvox      = cat(1, regs.numVox);
            info.peak_mm   = arrayfun(@peak_string, regs(:), 'UniformOutput', false);
            info.mean_stat = arrayfun(@(r) mean(double(r.Z)), regs(:));

            values_cluster    = [Tsub, array2table(vals, 'VariableNames', names)];
            direction_cluster = [info, summarize_direction(vals, xr, is_onesample, group_labels, alpha_zero)];
            disp(direction_cluster(:, [1 3 4 5 end]));

        end
    end
end


%% ========================================================================
% 3. PARCELS (PARCEL-WISE GLM)
% =========================================================================

if do_parcel

    fprintf('\n\n'); printhdr('PARCELS'); fprintf('\n\n');

    f_par = fullfile(resultsdir, ['parcelwise_stats_and_maps_', mygroupnamefield, '_', ...
                                  scaling_string, '_', results_suffix_parcel, '.mat']);

    if ~exist(f_par,'file')
        warning('No parcel-wise results at %s. Skipping parcels; check results_suffix_parcel.', f_par);
    else

        fprintf('reading %s\n', f_par);
        P  = load(f_par);
        ps = P.parcelwise_stats_results{contrast_idx};
        vn = ps.variable_names;
        if is_onesample
            j = find(strcmpi(vn, 'intercept'), 1);
        else
            j = find(strcmp(vn, regressor_name), 1);
        end
        if isempty(j)
            error('Regressor "%s" is not in the parcel-wise fit (variable_names: %s).', regressor_name, strjoin(vn, ', '));
        end

        rname = ['region_objs_' parcel_type];
        if ~isfield(P, rname)
            % c2a v8.6+ keeps them in c2a_regions_<results file>
            [f_parobj, par_how] = LaBGAScore_c2a_region_file(f_par);
            if ~strcmp(par_how, 'missing'), Wp = whos('-file', f_parobj); else, Wp = struct('name', {}); end
            if ~ismember(rname, {Wp.name})
                error('%s is in neither %s nor %s; has c2a been run on the parcel-wise results?', rname, f_par, f_parobj);
            end
            P.(rname) = getfield(load(f_parobj, rname), rname);
        end
        regs = P.(rname){contrast_idx};
        if iscell(regs), regs = regs{j}; end

        if isempty(regs)
            fprintf('No parcels survive %s for regressor "%s".\n', parcel_type, vn{j});
        else

            % The parcel-wise run saves the granularity it used, and a model's
            % parcel script often sets its own (DISCOVERIE model_2h: 3 in the
            % file, 1 in a2_set_default_options), so the saved value wins.
            % Granularity 1 is the atlas as it is: c2a only downsamples above it,
            % and downsample_parcellation rejects 'labels_1'.
            gran = atlas_granularity;
            if isfield(P, 'atlas_granularity') && ~isempty(P.atlas_granularity)
                if P.atlas_granularity ~= gran
                    fprintf('atlas_granularity %d from the parcel-wise results file (workspace: %d)\n', ...
                            P.atlas_granularity, gran);
                end
                gran = P.atlas_granularity;
            end
            atlas_ds = load_atlas(atlasname_glm);
            if gran ~= 1
                atlas_ds = downsample_parcellation(atlas_ds, ['labels_' num2str(gran)]);
            end

            raw_names  = {regs.shorttitle};
            is_nolabel = cellfun(@(x) isempty(x) || strcmpi(strtrim(x),'No label'), raw_names);
            if any(is_nolabel)
                fprintf('dropping %d region(s) with no atlas label (outside every parcel)\n', sum(is_nolabel));
            end
            keyword = raw_names(~is_nolabel);
            col_idx = nan(numel(keyword),1);
            for r = 1:numel(keyword)
                hits = find(strcmp(atlas_ds.labels, keyword{r}));
                if numel(hits) ~= 1
                    error(['Region "%s" matches %d labels in atlas "%s" at granularity %d; check that ' ...
                           'atlasname_glm matches the parcel-wise prep_3a run.'], ...
                           keyword{r}, numel(hits), atlasname_glm, gran);
                end
                col_idx(r) = hits;
            end
            [col_idx, ia] = unique(col_idx, 'stable');               % split parcels: extract once
            keyword = keyword(ia);
            fprintf('%d distinct parcel(s) survive %s\n', numel(col_idx), parcel_type);

            vals = ps.datmatrix(:, col_idx);
            if size(vals,1) ~= n
                error(['The parcel-wise datmatrix has %d rows but the design has %d. Set subject_filter ' ...
                       'and design_covs as in the parcel-wise prep_3a run.'], size(vals,1), n);
            end

            % Row alignment check 2 (note 3). The parcel fit's X is not saved, so
            % the check is only exact when the design holds this regressor alone.
            if numel(vn) <= 2
                Xp = [xr, ones(n,1)]; if is_onesample, Xp = ones(n,1); end
                bols = Xp \ vals;  bols = bols(1,:)';
                report_beta_check('parcels', bols, ps.betas(col_idx, j), []);
            else
                fprintf('parcels: beta check skipped (the design has covariates and the parcel fit''s X is not saved)\n');
            end

            names = matlab.lang.makeValidName(keyword(:));
            info = table();
            info.unit   = names;
            info.label  = keyword(:);
            info.t      = ps.tscores(col_idx, j);
            info.p      = ps.pvalues(col_idx, j);

            values_parcel    = [Tsub, array2table(vals, 'VariableNames', names)];
            direction_parcel = [info, summarize_direction(vals, xr, is_onesample, group_labels, alpha_zero)];
            disp(direction_parcel(:, [1 3 end]));

        end
    end
end


%% ========================================================================
% 4. A PRIORI ROIs
% =========================================================================

if do_roi

    fprintf('\n\n'); printhdr('ROIs'); fprintf('\n\n');

    f_roi = fullfile(resultsdir, ['roi_stats_', mygroupnamefield, '_', scaling_string, '_', ...
                                  results_suffix_roi, '.mat']);

    if ~exist(f_roi,'file')
        warning('No ROI results at %s. Skipping ROIs; check results_suffix_roi.', f_roi);
    else

        fprintf('reading %s\n', f_roi);
        R = load(f_roi);
        T = R.roi_means_table{contrast_idx};
        if height(T) ~= n
            error(['roi_means_table has %d rows but the design has %d. Set subject_filter and ' ...
                   'design_covs as in the ROI prep_3a run.'], height(T), n);
        end
        if ~is_onesample && ismember(regressor_name, T.Properties.VariableNames)
            if max(abs(double(T.(regressor_name)) - xr)) > 1e-8
                error('The "%s" column of roi_means_table does not match the design row by row.', regressor_name);
            end
            fprintf('row alignment: roi_means_table "%s" matches DAT row by row\n', regressor_name);
        end

        is_roi = varfun(@isnumeric, T, 'OutputFormat', 'uniform');
        is_roi(ismember(T.Properties.VariableNames, {'group', regressor_name})) = false;
        names  = T.Properties.VariableNames(is_roi);
        vals   = double(T{:, is_roi});

        info = table();
        info.unit = names(:);
        info.t = nan(numel(names),1); info.p = nan(numel(names),1); info.q_adaptiveFDR = nan(numel(names),1);
        if isfield(R,'roi_glm_stats') && numel(R.roi_glm_stats) >= contrast_idx && istable(R.roi_glm_stats{contrast_idx})
            G = R.roi_glm_stats{contrast_idx};
            eff = regressor_name; if is_onesample, eff = 'Intercept'; end
            for r = 1:numel(names)
                w = strcmpi(G.effect, eff) & strcmp(G.roi, names{r});
                if any(w)
                    info.t(r) = G.t(find(w,1)); info.p(r) = G.p(find(w,1));
                    if ismember('q_adaptiveFDR', G.Properties.VariableNames)
                        info.q_adaptiveFDR(r) = G.q_adaptiveFDR(find(w,1));
                    end
                end
            end
        end

        values_roi    = [Tsub, array2table(vals, 'VariableNames', names)];
        direction_roi = [info, summarize_direction(vals, xr, is_onesample, group_labels, alpha_zero)];
        disp(direction_roi(:, [1 2 3 end]));

    end
end


%% ========================================================================
% 5. SAVE
% =========================================================================

if dosave

    fprintf('\n\n'); printhdr('WRITING TABLES'); fprintf('\n\n');

    out = { 'cluster', values_cluster, direction_cluster, [lower(cluster_type) '_' results_suffix_vox]; ...
            'parcel',  values_parcel,  direction_parcel,  [parcel_type '_' results_suffix_parcel]; ...
            'roi',     values_roi,     direction_roi,     results_suffix_roi };

    for o = 1:size(out,1)
        if isempty(out{o,3}), continue, end
        stem = sprintf('%s_%s_%s_%s.csv', con_tag, scaling_string, out{o,4}, regressor_name);
        f1 = fullfile(resultsdir, ['extracted_values_'  out{o,1} '_' stem]);
        f2 = fullfile(resultsdir, ['direction_summary_' out{o,1} '_' stem]);
        writetable(out{o,2}, f1);  writetable(out{o,3}, f2);
        fprintf('wrote %s\nwrote %s\n', f1, f2);
    end

end

fprintf('\n\n'); printhdr('DONE'); fprintf('\n\n');


%% ========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function S = summarize_direction(vals, xr, is_onesample, group_labels, alpha_zero)
% Per-unit group means, SD, t and p against 0, and the direction label.

nu = size(vals,2);

if is_onesample
    [m, s, t, p] = deal(nan(nu,1));
    for u = 1:nu
        y = vals(:,u); y = y(isfinite(y));
        m(u) = mean(y); s(u) = std(y);
        [~, p(u), ~, st] = ttest(y); t(u) = st.tstat;
    end
    lab = repmat({'not different from 0'}, nu, 1);
    lab(p < alpha_zero & m > 0) = {'activation'};
    lab(p < alpha_zero & m < 0) = {'deactivation'};
    S = table(m, s, t, p, lab, 'VariableNames', {'mean','sd','t_vs0','p_vs0','direction'});
    return
end

codes = [max(xr), min(xr)];
gl    = matlab.lang.makeValidName(group_labels);
S = table();
st_all = zeros(nu,2); m_all = nan(nu,2);
for g = 1:2
    [m, s, t, p] = deal(nan(nu,1));
    for u = 1:nu
        y = vals(xr == codes(g), u); y = y(isfinite(y));
        m(u) = mean(y); s(u) = std(y);
        [~, p(u), ~, st] = ttest(y); t(u) = st.tstat;
    end
    S.(['mean_' gl{g}])   = m;
    S.(['sd_' gl{g}])     = s;
    S.(['t_vs0_' gl{g}])  = t;
    S.(['p_vs0_' gl{g}])  = p;
    st_all(:,g) = sign(m) .* (p < alpha_zero);
    m_all(:,g)  = m;
end
S.difference = m_all(:,1) - m_all(:,2);
S.direction  = arrayfun(@(u) direction_label(m_all(u,:), st_all(u,:), group_labels), (1:nu)', 'UniformOutput', false);

end


function lab = direction_label(m, st, group_labels)
% m, st: [higher-code group G, lower-code group R]; st is -1/0/+1 (the sign
% of the mean if p < alpha, else 0). Read from G's side, as a paper would.

G = group_labels{1}; R = group_labels{2};
higher = m(1) >= m(2);

switch sprintf('%d%d', st(2), st(1))                 % R then G
    case '11'
        if higher, lab = sprintf('stronger activation in %s', G); else, lab = sprintf('weaker activation in %s', G); end
    case '-1-1'
        if higher, lab = sprintf('less deactivation in %s', G); else, lab = sprintf('stronger deactivation in %s', G); end
    case '01',   lab = sprintf('activation in %s only', G);
    case '10',   lab = sprintf('activation in %s only', R);
    case '0-1',  lab = sprintf('deactivation in %s only', G);
    case '-10',  lab = sprintf('deactivation in %s only', R);
    case '-11',  lab = sprintf('crossover: deactivation in %s, activation in %s', R, G);
    case '1-1',  lab = sprintf('crossover: activation in %s, deactivation in %s', R, G);
    otherwise,   lab = 'neither group differs from 0';
end

end


function s = peak_string(r)
% mm coordinates of the voxel with the largest absolute statistic.

if isempty(r.Z) || isempty(r.XYZmm)
    s = mat2str(round(r.mm_center));
    return
end
[~, i] = max(abs(double(r.Z)));
s = mat2str(round(r.XYZmm(:,i)'));

end


function regs = label_regions(regs, atlasname)
% Atlas labels for rebuilt regions, as c2a gives them; names stay generic if this fails.

if isempty(regs), return, end
try
    if ~isempty(atlasname)
        regs = autolabel_regions_using_atlas(regs, load_atlas(atlasname));
    else
        regs = autolabel_regions_using_atlas(regs);
    end
catch ME
    warning('%s', ['Could not label the rebuilt regions (' ME.message '); names stay generic.']);
end

end


function report_beta_check(what, bols, bfit, rs)
% Note 3, check 2: the regressor's OLS beta on the extracted values against
% the fitted betas averaged over each unit.

ok = isfinite(bols) & isfinite(bfit);
if sum(ok) < 1, return, end
is_robust = false;
if ~isempty(rs) && isfield(rs.input_parameters, 'do_robust'), is_robust = logical(rs.input_parameters.do_robust); end
if sum(ok) >= 3
    c = corr(bols(ok), bfit(ok));
else
    c = NaN;
end
nsign = sum(sign(bols(ok)) ~= sign(bfit(ok)));
rtxt = 'n/a (< 3 units)';
if isfinite(c), rtxt = sprintf('%.3f', c); end
fprintf('%s: OLS beta on the extracted values vs fitted beta: r = %s, max |diff| = %.3g, sign differs in %d of %d%s\n', ...
        what, rtxt, max(abs(bols(ok) - bfit(ok))), nsign, sum(ok), ...
        repmat(' (robust fit: close, not identical)', 1, is_robust));
if nsign > 0
    warning('%s: the extracted values disagree in sign with the fit in %d unit(s); check the row alignment and the data object.', what, nsign);
end

end
