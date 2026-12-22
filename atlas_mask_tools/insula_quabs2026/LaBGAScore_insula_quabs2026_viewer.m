function htmlpath = LaBGAScore_insula_quabs2026_viewer(images, varargin)
% LaBGAScore_insula_quabs2026_viewer  Write the insula-region viewer, optionally with your images preloaded.
%
% Writes a single self-contained .html page showing the four insula regions of
% Quabs et al. (Nature 2026) on the MNI152 2009c template, with any images or
% CANlab objects you pass preloaded as overlays. The page reports, for every
% overlay, how much of it falls in each region and how much of each region it
% covers; more .nii/.nii.gz files can still be dropped on it in the browser.
%
% :Usage:
% ::
%
%     htmlpath = LaBGAScore_insula_quabs2026_viewer(images, [optional inputs])
%
% :Inputs:
%
%   **images:**
%        {} for the plain viewer, or one item or a cell array of items, each:
%          - a path to a .nii or .nii.gz file,
%          - an fmri_data, fmri_mask_image or statistic_image object (first
%            image only; a statistic_image is written thresholded, see
%            'thresh'),
%          - an atlas object (written as its index image: threshold "between
%            a and b" in the page to show single parcels; to get one overlay
%            per parcel use LaBGAScore_insula_quabs2026_overlap(..., 'viewer')),
%          - a region object array (converted with region2atlas).
%        Everything must be in MNI space; any voxel size.
%
% :Optional Inputs:
%
%   **'names', cellstr:**
%        overlay names shown in the page; default: file name, or the object's
%        variable name / class.
%
%   **'fname', char:**
%        output .html; default fullfile(pwd, 'insula_quabs2026_viewer.html').
%
%   **'quabs_dir', char:**
%        folder with the outputs of LaBGAScore_atlas_insula_quabs2026.m
%        (insula_quabs2026_viewer_data.js); default: the 'downloaded' folder
%        next to this function.
%
%   **'thresh', logical:**
%        write statistic_image objects thresholded (zeroing non-significant
%        voxels); default true, as canlab_niivue.
%
%   **'open':**
%        open the page in the system browser (web(..., '-browser')).
%
% :Outputs:
%
%   **htmlpath:**  full path of the page written.
%
% :Examples:
% ::
%
%     t = threshold(ttest(dat), .05, 'fdr');
%     LaBGAScore_insula_quabs2026_viewer({t, 'my_roi.nii'}, 'names', {'t FDR .05', 'my ROI'}, ...
%         'fname', fullfile(resultsdir, 'insula_viewer.html'));
%
% :See also:
%   LaBGAScore_atlas_insula_quabs2026 (builds what this needs; run it first),
%   LaBGAScore_insula_quabs2026_overlap (the same overlap numbers in MATLAB),
%   canlab_niivue (CanlabCore's general viewer; this page inlines its NiiVue
%   build, and canlab_niivue(obj, 'atlas', atlas_obj) with the Quabs atlas
%   object names these regions under the crosshair)
%
% ..
%     2026-12-22  v1.0  Lukas Van Oudenhove, with Claude; page by Lixin Qiu.
%     Object -> NIfTI follows canlab_niivue's local_resolve_image.
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

here = fileparts(mfilename('fullpath'));

p = inputParser;
p.addParameter('names', {}, @iscell);
p.addParameter('fname', fullfile(pwd, 'insula_quabs2026_viewer.html'), @(x) ischar(x) || isstring(x));
p.addParameter('quabs_dir', fullfile(here, 'downloaded'), @(x) ischar(x) || isstring(x));
p.addParameter('thresh', true, @islogical);
p.addParameter('open', false, @islogical);
p.parse(varargin{:});
o = p.Results;

if ~iscell(images) || isa(images, 'region'), images = {images}; end
if ~isempty(o.names) && numel(o.names) ~= numel(images)
    error('%d names for %d images', numel(o.names), numel(images));
end

% ---- the pieces of the page -----------------------------------------------
template_file = fullfile(here, 'insula_quabs2026_viewer_template.html');
data_file = fullfile(char(o.quabs_dir), 'insula_quabs2026_viewer_data.js');
if ~exist(data_file, 'file')
    error('%s not found: run LaBGAScore_atlas_insula_quabs2026.m first (or pass ''quabs_dir'').', data_file);
end
cn = which('canlab_niivue');
niivue_file = fullfile(fileparts(cn), 'assets', 'niivue.js');
if isempty(cn) || ~exist(niivue_file, 'file')
    error(['CanlabCore''s canlab_niivue (Visualization_functions/canlab_niivue/assets/niivue.js) is not on the path. ' ...
        'Update CanlabCore (canlab_niivue was added 2026-06).']);
end

% ---- overlays ---------------------------------------------------------------
tmpdir = tempname; mkdir(tmpdir);
cleaner = onCleanup(@() rmdir(tmpdir, 's'));
ov = '';
for i = 1:numel(images)
    [gz, nm] = local_to_niigz(images{i}, fullfile(tmpdir, sprintf('overlay%d.nii.gz', i)), o.thresh);
    if ~isempty(o.names), nm = o.names{i}; end
    nm = regexprep(char(nm), '\.nii(\.gz)?$', '');
    fid = fopen(gz, 'r'); b = fread(fid, inf, '*uint8'); fclose(fid);
    ov = [ov sprintf('{"name": %s, "data": "%s"}', local_jsstr([nm '.nii.gz']), matlab.net.base64encode(b'))]; %#ok<AGROW>
    if i < numel(images), ov = [ov ', ']; end %#ok<AGROW>
end

% ---- assemble -----------------------------------------------------------------
html = local_read(template_file);
local_check_once(html, '/*__INSULA_QUABS2026_DATA__*/');
local_check_once(html, '/*__NIIVUE_LIBRARY__*/');
html = strrep(html, '/*__INSULA_QUABS2026_DATA__*/', [local_read(data_file) newline 'window.NII_OVERLAYS = [' ov '];']);
html = strrep(html, '/*__NIIVUE_LIBRARY__*/', local_read(niivue_file));   % last: nothing is replaced inside the library

htmlpath = char(o.fname);
d = fileparts(htmlpath);
if ~isempty(d) && ~exist(d, 'dir'), mkdir(d); end
fid = fopen(htmlpath, 'w', 'n', 'UTF-8'); fwrite(fid, html, 'char'); fclose(fid);
fprintf('insula viewer: %s (%.1f MB, %d overlay(s))\n', htmlpath, numel(html) / 2^20, numel(images));

if o.open, web(htmlpath, '-browser'); end

end


function [gz, nm] = local_to_niigz(im, gz, do_thresh)
% any supported input -> gzipped NIfTI at gz; nm = a default name
if ischar(im) || isstring(im)
    im = char(im);
    if ~exist(im, 'file'), error('file not found: %s', im); end
    [~, nm, ext] = fileparts(im); nm = [nm ext];
    if endsWith(im, '.gz')
        copyfile(im, gz);
    else
        tmp = strrep(gz, '.nii.gz', '.nii');
        copyfile(im, tmp); gzip(tmp); delete(tmp);
    end
    return
end
if isa(im, 'region')
    nm = 'regions';
    im = region2atlas(im);
end
if ~isa(im, 'image_vector')
    error('unsupported input of class %s: give a .nii path or a CANlab image_vector/atlas/region object', class(im));
end
if isa(im, 'atlas')
    nm = local_tern(isempty(im.atlas_name), 'atlas', im.atlas_name);
elseif ~exist('nm', 'var')
    nm = class(im);
end
if size(im.dat, 2) > 1
    warning('%s holds %d images; only the first is shown.', nm, size(im.dat, 2));
    im = get_wh_image(im, 1);
end
nii = strrep(gz, '.nii.gz', '.nii');
args = {'fname', nii, 'overwrite'};
if do_thresh && isa(im, 'statistic_image'), args = [args, {'thresh'}]; end
write(im, args{:});
gzip(nii); delete(nii);
end

function s = local_read(f)
fid = fopen(f, 'r', 'n', 'UTF-8'); s = fread(fid, inf, '*char')'; fclose(fid);
end

function local_check_once(s, token)
if numel(strfind(s, token)) ~= 1
    error('viewer template: %s not found exactly once', token);
end
end

function s = local_jsstr(x)
s = ['"' regexprep(x, '(["\\])', '\\$1') '"'];
end

function v = local_tern(t, a, b)
if t, v = a; else, v = b; end
end
