function [T, info] = LaBGAScore_insula_quabs2026_overlap(obj, varargin)
% LaBGAScore_insula_quabs2026_overlap  How an image, ROI set or atlas maps onto the four insula regions of Quabs et al. (2026).
%
% For each UNIT of the input (the whole map for an image, each parcel or label
% group for an atlas, each region for a region object) reports its volume, the
% share of it inside each of the eight Quabs regions (I-IV x left/right), the
% share of each Quabs region it covers, and the best Dice overlap. Also returns
% which units make up each Quabs region, and can write the same as markdown
% tables and as a viewer page with one overlay per unit.
%
% :Usage:
% ::
%
%     [T, info] = LaBGAScore_insula_quabs2026_overlap(obj, [optional inputs])
%
% :Inputs:
%
%   **obj:**
%        - a path to a .nii/.nii.gz image (nonzero voxels form one unit),
%        - an fmri_data / fmri_mask_image / statistic_image object (first
%          image; nonzero voxels; a statistic_image counts only significant
%          voxels if it has been thresholded, see 'thresh'),
%        - an atlas object (one unit per parcel, or per distinct name at the
%          label level given by 'level'),
%        - a region object array (one unit per region, via region2atlas).
%        In MNI space (any voxel size); MNI152 2009c (fMRIPrep's
%        MNI152NLin2009cAsym) is the regions' own space.
%
% :Optional Inputs:
%
%   **'level', char:**    atlas label field defining the units: 'labels'
%                         (default, one unit per parcel), 'labels_2', ...
%   **'name', char:**     name of the single unit for image input
%   **'min_mm3', n:**     drop units with less than n mm3 inside the Quabs
%                         regions from T (default 1, i.e. no overlap at all)
%   **'all':**            keep every unit in T
%   **'thresh', logical:** statistic_image: count only significant voxels
%                         (.sig) when it has been thresholded (default true)
%   **'markdown', file:** write the two summary tables as markdown
%   **'md_min_pct', p:**  markdown: list units with >= p% of themselves in, or
%                         >= p% of a region covered by them (default 5)
%   **'viewer', file:**   write the viewer page with one overlay per unit
%                         that overlaps (largest first, at most 'viewer_max',
%                         default 30); for image input, the image itself
%   **'quabs_dir', dir:** outputs of LaBGAScore_atlas_insula_quabs2026.m;
%                         default: the 'downloaded' folder next to this file
%   **'noverbose':**      do not print the table
%
% :Outputs:
%
%   **T:**  table, one row per unit: unit, mm3, pct_outside, pct_in_insula,
%           pct_<region> (share of the unit in each of the 8 regions),
%           cover_<region> (share of each region covered by the unit),
%           best_dice, best_region. Regions: I_L ... IV_L, I_R ... IV_R.
%   **info:** struct: .regions (8 names), .region_mm3, .units, .unit_mm3,
%           .overlap_mm3 (units x 8), .composition (8 x units: share of
%           each region made up by each unit), .level.
%
% :Method:
%
%   Volumes are voxel counts x voxel volume in the input's own space. The
%   overlap samples the input, by nearest neighbour, at the 1 mm voxels of the
%   Quabs regions (25,662 mm3), so nothing is resampled or interpolated.
%   pct_outside = 100 - pct_in_insula.
%
% :Examples:
% ::
%
%     % how canlab2024's coarse insula groups relate to the four regions
%     atl = load_atlas('canlab2024_fine_2mm');
%     T = LaBGAScore_insula_quabs2026_overlap(atl, 'level', 'labels_4');
%
%     % a study's ROI set, with a viewer page
%     load(fullfile(maskdir, 'm1_rois_reward.mat'));   % whatever the ROI file holds
%     T = LaBGAScore_insula_quabs2026_overlap(roi_atlas, 'viewer', 'rois_insula.html');
%
%     % a thresholded result map
%     T = LaBGAScore_insula_quabs2026_overlap(threshold(t, .05, 'fdr'), 'name', 'pain > rest');
%
% :See also:
%   LaBGAScore_atlas_insula_quabs2026, LaBGAScore_insula_quabs2026_viewer
%
% ..
%     2026-12-22  v1.0  Lukas Van Oudenhove, with Claude
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

here = fileparts(mfilename('fullpath'));

% ---- options -------------------------------------------------------------------
keepall = any(strcmpi(varargin, 'all'));        varargin(strcmpi(varargin, 'all')) = [];
verbose = ~any(strcmpi(varargin, 'noverbose')); varargin(strcmpi(varargin, 'noverbose')) = [];
p = inputParser;
p.addParameter('level', 'labels', @(x) ischar(x) || isstring(x));
p.addParameter('name', '', @(x) ischar(x) || isstring(x));
p.addParameter('min_mm3', 1, @isscalar);
p.addParameter('thresh', true, @islogical);
p.addParameter('markdown', '', @(x) ischar(x) || isstring(x));
p.addParameter('md_min_pct', 5, @isscalar);
p.addParameter('viewer', '', @(x) ischar(x) || isstring(x));
p.addParameter('viewer_max', 30, @isscalar);
p.addParameter('quabs_dir', fullfile(here, 'downloaded'), @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
o = p.Results;
level = char(o.level);

rnames = {'I_L', 'II_L', 'III_L', 'IV_L', 'I_R', 'II_R', 'III_R', 'IV_R'};

% ---- the Quabs regions (1 mm) ------------------------------------------------------
qf = fullfile(char(o.quabs_dir), 'insula_quabs2026_labels_1mm.nii');
if ~exist(qf, 'file')
    error('%s not found: run LaBGAScore_atlas_insula_quabs2026.m first (or pass ''quabs_dir'').', qf);
end
VQ = spm_vol(qf);
Q = spm_read_vols(VQ);
qidx = find(Q > 0);
qlab = Q(qidx);
[qi, qj, qk] = ind2sub(VQ.dim, qidx);
qxyz = VQ.mat * [qi qj qk ones(numel(qi), 1)]';
region_mm3 = accumarray(qlab, 1, [8 1])' * abs(det(VQ.mat(1:3, 1:3)));

% ---- the input as a unit-index volume U (0 = none) with its affine M ------------------
input_obj = obj;
if ischar(obj) || isstring(obj)
    fname = char(obj);
    if ~exist(fname, 'file'), error('file not found: %s', fname); end
    [~, nm] = fileparts(regexprep(fname, '\.gz$', ''));
    obj = fmri_data(fname, 'noverbose');
    if isempty(o.name), o.name = nm; end
end
if isa(obj, 'region')
    obj = region2atlas(obj);
    level = 'labels';
end

if isa(obj, 'atlas')

    U0 = reconstruct_image(obj);
    if ~isprop(obj, level) || numel(obj.(level)) ~= num_regions(obj)
        error('atlas has no label field ''%s'' with one entry per parcel', level);
    end
    names = obj.(level)(:);
    empty_names = cellfun(@isempty, names);
    names(empty_names) = arrayfun(@(k) sprintf('parcel_%d', k), find(empty_names), 'UniformOutput', false);
    [units, ~, g] = unique(names, 'stable');
    U = zeros(size(U0));
    U(U0 > 0) = g(U0(U0 > 0));
    M = obj.volInfo.mat;
    is_map = false;

elseif isa(obj, 'image_vector')

    if size(obj.dat, 2) > 1
        warning('%d images: only the first is used', size(obj.dat, 2));
        obj = get_wh_image(obj, 1);
    end
    if o.thresh && isa(obj, 'statistic_image') && ~isempty(obj.sig) && ~all(obj.sig(:))
        obj.dat(~obj.sig(:, 1), 1) = 0;
    end
    V3 = reconstruct_image(obj);
    U = double(V3 ~= 0 & ~isnan(V3));
    M = obj.volInfo.mat;
    if isempty(o.name), o.name = class(obj); end
    units = {char(o.name)};
    is_map = true;

else
    error('unsupported input of class %s', class(obj));
end

K = numel(units);
unit_mm3 = accumarray(U(U > 0), 1, [K 1]) * abs(det(M(1:3, 1:3)));

% ---- sample the units at the Quabs voxels ------------------------------------------------
vox = round(M \ qxyz);
inb = all(vox(1:3, :) >= 1, 1) & vox(1, :) <= size(U, 1) & vox(2, :) <= size(U, 2) & vox(3, :) <= size(U, 3);
u = zeros(numel(qlab), 1);
u(inb) = U(sub2ind(size(U), vox(1, inb), vox(2, inb), vox(3, inb)));
hit = u > 0;
ov = accumarray([u(hit) qlab(hit)], 1, [K 8]) * abs(det(VQ.mat(1:3, 1:3)));   % mm3

% ---- table --------------------------------------------------------------------------------------
in_mm3 = sum(ov, 2);
pct = 100 * ov ./ max(unit_mm3, eps);
cover = 100 * ov ./ region_mm3;
dice = 2 * ov ./ (unit_mm3 + region_mm3);
[bd, bi] = max(dice, [], 2);

T = table(units, unit_mm3, 100 - 100 * in_mm3 ./ max(unit_mm3, eps), 100 * in_mm3 ./ max(unit_mm3, eps), ...
    'VariableNames', {'unit', 'mm3', 'pct_outside', 'pct_in_insula'});
for r = 1:8, T.(['pct_' rnames{r}]) = pct(:, r); end
for r = 1:8, T.(['cover_' rnames{r}]) = cover(:, r); end
T.best_dice = bd;
T.best_region = rnames(bi)';

info = struct('regions', {rnames}, 'region_mm3', region_mm3, 'units', {units}, 'unit_mm3', unit_mm3, ...
    'overlap_mm3', ov, 'composition', 100 * ov' ./ region_mm3', 'level', level);

keep = keepall | in_mm3 >= o.min_mm3;
T = T(keep, :);

if verbose
    fprintf('\n%d of %d unit(s) overlap the Quabs 2026 insula regions (%s)\n', sum(in_mm3 > 0), K, ...
        local_tern(is_map, 'image', ['atlas level ' level]));
    disp(T(:, [{'unit', 'mm3', 'pct_outside'}, strcat('pct_', rnames), {'best_dice', 'best_region'}]));
end

% ---- markdown ------------------------------------------------------------------------------------------
if strlength(o.markdown) > 0
    local_markdown(char(o.markdown), units, unit_mm3, ov, region_mm3, rnames, o.md_min_pct, level);
end

% ---- viewer --------------------------------------------------------------------------------------------
if strlength(o.viewer) > 0
    if is_map
        LaBGAScore_insula_quabs2026_viewer({input_obj}, 'names', units, 'fname', char(o.viewer), ...
            'quabs_dir', char(o.quabs_dir), 'thresh', o.thresh);
    else
        [~, ord] = sort(in_mm3, 'descend');
        ord = ord(in_mm3(ord) > 0);
        if numel(ord) > o.viewer_max
            warning('%d units overlap; the viewer shows the %d largest overlaps', numel(ord), o.viewer_max);
            ord = ord(1:o.viewer_max);
        end
        tmpdir = tempname; mkdir(tmpdir);
        cleaner = onCleanup(@() rmdir(tmpdir, 's'));
        files = cell(1, numel(ord));
        for n = 1:numel(ord)
            files{n} = fullfile(tmpdir, sprintf('unit%03d.nii', n));
            V = struct('fname', files{n}, 'dim', size(U), 'dt', [spm_type('uint8') 0], 'mat', M, 'pinfo', [1; 0; 0], ...
                'descrip', units{ord(n)});
            spm_write_vol(V, double(U == ord(n)));
        end
        LaBGAScore_insula_quabs2026_viewer(files, 'names', units(ord)', 'fname', char(o.viewer), 'quabs_dir', char(o.quabs_dir));
    end
end

end


function local_markdown(fname, units, unit_mm3, ov, region_mm3, rnames, minp, level)
% two tables: units -> regions (hemispheres summed), and regions -> units
rom = {'I', 'II', 'III', 'IV'};
inn = sum(ov, 2);
pct = 100 * ov ./ max(unit_mm3, eps);
cov = 100 * ov ./ region_mm3;
dice = 2 * ov ./ (unit_mm3 + region_mm3);
show = find(any(pct >= minp, 2) | any(cov >= minp, 2));
[~, o2] = sort(units(show)); show = show(o2);

fid = fopen(fname, 'w', 'n', 'UTF-8');
fprintf(fid, '**Units at level `%s` → Quabs regions.** Units with ≥ %g%% of their volume in, or covering ≥ %g%% of, a Quabs region. Percent of the unit''s volume; left and right regions summed (units are lateralised, so one side carries it).\n\n', level, minp, minp);
fprintf(fid, '| unit | mm³ | outside | I | II | III | IV | best Dice |\n|---|---:|---:|---:|---:|---:|---:|---|\n');
for k = show'
    pr = pct(k, 1:4) + pct(k, 5:8);
    [bd, bi] = max(dice(k, :));
    cells = arrayfun(@(v) local_pct(v), pr, 'UniformOutput', false);
    fprintf(fid, '| `%s` | %s | %s | %s | %.2f (%s) |\n', units{k}, local_int(unit_mm3(k)), local_pct(100 - 100 * inn(k) / unit_mm3(k)), ...
        strjoin(cells, ' | '), bd, strrep(rnames{bi}, '_', ' '));
end
fprintf(fid, '\n**Quabs regions → units at level `%s`.** Share of each region made up by each unit (≥ %g%%).\n\n', level, minp);
fprintf(fid, '| region | mm³ | made up of |\n|---|---:|---|\n');
for r = 1:8
    [c, ordr] = sort(cov(:, r), 'descend');
    sel = ordr(c >= minp);
    parts = arrayfun(@(k) sprintf('`%s` %s', units{k}, local_pct(cov(k, r))), sel, 'UniformOutput', false);
    rest = 100 - sum(cov(:, r));
    hemi = local_tern(r <= 4, 'L', 'R');
    fprintf(fid, '| %s %s | %s | %s; not in any unit %s |\n', rom{mod(r - 1, 4) + 1}, hemi, local_int(region_mm3(r)), strjoin(parts', ', '), local_pct(rest));
end
fclose(fid);
end

function s = local_pct(v)
if v < 0.5, s = '0%'; else, s = sprintf('%.0f%%', v); end
end

function s = local_int(v)
s = regexprep(sprintf('%d', round(v)), '(\d)(?=(\d{3})+$)', '$1,');
end

function v = local_tern(t, a, b)
if t, v = a; else, v = b; end
end
