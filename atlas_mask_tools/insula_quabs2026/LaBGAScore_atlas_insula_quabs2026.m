%% LaBGAScore_atlas_insula_quabs2026.m
%
%
% *USAGE*
%
% Downloads the four functional insula regions of Quabs et al. (Nature 2026)
% from the authors' GitHub repository at a fixed commit, checks every file
% against its SHA-256 hash, and builds from them, in outdir:
%
%   insula_quabs2026_labels_1mm.nii           label image, 1 mm, values 1-8
%   insula_quabs2026_atlas_object.mat         CANlab atlas object (atlas_obj), 1 mm
%   insula_quabs2026_labels_2mm.nii           the same on the 2 mm analysis grid
%   insula_quabs2026_2mm_atlas_object.mat     CANlab atlas object (atlas_obj), 2 mm
%   insula_quabs2026_viewer.html              self-contained interactive viewer
%   insula_quabs2026_viewer_data.js           the viewer's embedded images, reused
%                                             by LaBGAScore_insula_quabs2026_overlap
%   source/                                   the downloaded files, unchanged
%
% Nothing here needs a study: run it once per server (the default outdir is the
% gitignored folder 'downloaded' next to this script, so one copy serves every
% LaBGAScore user on that clone), or point outdir at your own folder.
%
% Rerunning is safe: files already downloaded and matching their hash are not
% downloaded again; everything else is rebuilt.
%
%
% *THE REGIONS* (Quabs et al. 2026, Fig. 1)
%
% k-means clusters of Julich-Brain insula areas by their responses to
% intracranial electrical stimulation (87 participants):
%
%   I    dorsal-posterior   Ig1-3, Id2 (+ Id4)   pain, temperature, somatotopic somatosensation
%   II   ventral-posterior  Id3, Id5, Ia1, Ia2   somatosensation across several body parts
%   III  mid-anterior       Id6, Id9             visceral sensations, anxiety
%   IV   anterior-polar     Id7, Id8, Id10       silent to stimulation; salience detection;
%                                                strongest outflow to I-III and prefrontal cortex
%
% The repository files are named region_1..4, which are regions I..IV (checked
% against the repository's electrode table, see VALIDATION.md).
%
%
% *ATLAS LABELS*
%
%   labels     Ins_I_dorsal_posterior_L ... Ins_IV_anterior_polar_R   (indices 1-4 left, 5-8 right)
%   labels_2   Ins_I_L ... Ins_IV_R
%   labels_3   Ins_posterior_L / Ins_anterior_L / ..._R   (I+II posterior, III+IV anterior)
%   labels_4   Ins_L / Ins_R
%
% select_atlas_subset matches SUBSTRINGS: 'Ins_I' also selects Ins_II,
% Ins_III and Ins_IV. Select with the full label at the 'labels' level
% ('Ins_I_dorsal_posterior_L') or pass 'exact'.
%
%
% *SPACE*
%
% MNI152 2009c nonlinear asymmetric, the space of fMRIPrep's MNI152NLin2009cAsym
% output, on exactly the grid of the bundled 1 mm masks (193x229x193, origin
% -96,-132,-78; checked here). The 2 mm label image is on the grid of the
% bundled 2 mm GM masks and fMRIPrep's res-02 output (97x115x97, origin
% -96.5,-132.5,-78.5; checked here). That grid is offset by half a 1 mm voxel,
% so each 2 mm voxel holds exactly eight 1 mm voxels, and it takes the region
% holding at least four of them (a majority vote, no interpolation).
%
%
% *OPTIONS*
%
% * outdir             where everything is written; default: <this folder>/downloaded
% * write_viewer       true/false: build insula_quabs2026_viewer.html (downloads
%                      the 17 MB MNI template from the same repository)
%
%
% *LICENSE*
%
% The authors' repository has no license, so LaBGAScore ships no copy of the
% masks; this script fetches them. A license was requested (2026-12-22).
% Cite: Quabs J, ..., Parvizi J. Functional architecture of the human insula.
% Nature 660, 158-167 (2026). https://doi.org/10.1038/s41586-026-11175-2
%
%
% *DEPENDENCIES*
%
% CanlabCore (atlas class; for the viewer, Visualization_functions/canlab_niivue,
% whose pinned NiiVue build is inlined into the page), SPM12 (image I/O),
% MATLAB R2017a+ (websave, matlab.net.base64encode), internet access to
% raw.githubusercontent.com.
%
%
% *SEE ALSO*
%
% LaBGAScore_insula_quabs2026_overlap.m   overlap of any image or CANlab object
%                                         (fmri_data, statistic_image, atlas,
%                                         region) with the four regions
% LaBGAScore_insula_quabs2026_viewer.m    the viewer with your own images or
%                                         objects preloaded
% LaBGAScore_atlas_insula_quabs2026_vs_canlab2024.m   the tables in the README
% canlab_niivue(obj, 'atlas', atlas_obj)  CanlabCore's viewer, with these
%                                         regions named under the crosshair
% README.md in this folder
%
%
% ..
%     2026-12-22  v1.0  Lukas Van Oudenhove, with Claude; viewer by Lixin Qiu
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..


% Set options
% -------------------------------------------------------------------------

outdir = '';                % '' = <this folder>/downloaded
write_viewer = true;


% Fixed source: commit, files, hashes
% -------------------------------------------------------------------------

repo_commit = '6072003b285a0dc39912c340f80a56a5098a7c76';
base_url = ['https://raw.githubusercontent.com/lbcn-stanford/Nature2026/' repo_commit '/'];

src = { ...
    'region_1_lh.nii.gz', 'abf85148fb1d9ef2f4d402687d2adec8ce1c15a4947b45338c2ee78283448628'; ...
    'region_2_lh.nii.gz', '666f7ee93d701c3d87cd53dc008548f6a7404c4a54ae538112fe25bd7415afb0'; ...
    'region_3_lh.nii.gz', 'a6c3501e4f9ea9570b74a19777e24c2f697088902cccc7f6988a983e4b33055b'; ...
    'region_4_lh.nii.gz', 'a7977a9c385595a0a6f08e0bbdb4df9659d920aebe8cc01d96e00ee0453ee91c'; ...
    'region_1_rh.nii.gz', '3ea813042132b55e43255ece4fedfc4ae3abf7f0204b349036e20b99ad5fd75c'; ...
    'region_2_rh.nii.gz', 'eb80ffb6a8d2e04e854891b0d207911eeca49b2dd419ce66b0988f5c091face3'; ...
    'region_3_rh.nii.gz', '973aa08e77920ed4a2f5b9732bb728ad2d1358e2a5c50ac1d98e458fe4f68628'; ...
    'region_4_rh.nii.gz', '65217cbded9d46a3d69c52b77d1fc78ec93e70bc0c0e5e6f901862c9314191c4'};
template_src = {'mni_icbm152_t1_tal_nlin_asym_09c.nii', '67fe8b2e8fed7fa318d293e79a31416f5b31d70f0330312f58125fcd3dde43a1'};

% voxel counts of the eight masks at this commit (left I-IV, right I-IV)
expected_nvox = [2953 2987 3618 3326 2838 3162 3557 3221];

region_names = {'Ins_I_dorsal_posterior', 'Ins_II_ventral_posterior', 'Ins_III_mid_anterior', 'Ins_IV_anterior_polar'};
region_short = {'Ins_I', 'Ins_II', 'Ins_III', 'Ins_IV'};
region_division = {'Ins_posterior', 'Ins_posterior', 'Ins_anterior', 'Ins_anterior'};
region_desc = { ...
    'Quabs et al. 2026 region I, dorsal-posterior insula (Julich-Brain Ig1-3, Id2, Id4): pain, temperature, somatotopic somatosensation'; ...
    'Quabs et al. 2026 region II, ventral-posterior insula (Julich-Brain Id3, Id5, Ia1, Ia2): somatosensation across several body parts'; ...
    'Quabs et al. 2026 region III, mid-anterior insula (Julich-Brain Id6, Id9): visceral sensations, anxiety'; ...
    'Quabs et al. 2026 region IV, anterior-polar insula (Julich-Brain Id7, Id8, Id10): silent to stimulation, salience detection'};
reference = ['Quabs J, Pantis S, Chen G, Huang W, Ma E, del Vecchio M, Lyu D, Wang C, Avanzini P, Buch V, ' ...
    'Ramayya AG, Caspers S, Vogel H, Parvizi J. Functional architecture of the human insula. ' ...
    'Nature 660, 158-167 (2026). https://doi.org/10.1038/s41586-026-11175-2. Masks: github.com/lbcn-stanford/Nature2026 @ ' repo_commit(1:7)];


% Directories
% -------------------------------------------------------------------------

here = fileparts(mfilename('fullpath'));
if isempty(outdir), outdir = fullfile(here, 'downloaded'); end
srcdir = fullfile(outdir, 'source');
if ~exist(srcdir, 'dir'), mkdir(srcdir); end

bundled_1mm = fullfile(here, '..', 'brain_masks', 'brain_mask_fmriprep20_template_0.nii');
bundled_2mm = fullfile(here, '..', 'gray_matter_masks', 'gm_mask_canlab2023_coarse_fmriprep20_0_20.nii');


% Download and verify
% -------------------------------------------------------------------------

files = src;
if write_viewer, files = [files; template_src]; end

for f = 1:size(files, 1)

    fn = fullfile(srcdir, files{f, 1});

    if ~(exist(fn, 'file') && strcmp(local_sha256(fn), files{f, 2}))
        fprintf('downloading %s\n', files{f, 1});
        websave(fn, [base_url files{f, 1}]);
    end

    h = local_sha256(fn);
    if ~strcmp(h, files{f, 2})
        error(['%s does not match its SHA-256 at commit %s (got %s).\n' ...
            'The file changed upstream or the download was corrupted; do not use it.'], files{f, 1}, repo_commit(1:7), h);
    end

end
fprintf('all %d source files present and verified (commit %s)\n', size(files, 1), repo_commit(1:7));


% Label image, 1 mm: left I-IV = 1-4, right I-IV = 5-8
% -------------------------------------------------------------------------

Vref = spm_vol(bundled_1mm);
lab = zeros(Vref.dim);

for f = 1:8

    nii = local_gunzip(fullfile(srcdir, src{f, 1}));
    V = spm_vol(nii);

    if ~isequal(V.dim, Vref.dim) || max(abs(V.mat(:) - Vref.mat(:))) > 1e-4
        error('%s is not on the grid of %s', src{f, 1}, bundled_1mm);
    end

    m = spm_read_vols(V) ~= 0;

    if any(lab(m))
        error('%s overlaps an earlier region', src{f, 1});
    end

    if nnz(m) ~= expected_nvox(f)
        error('%s has %d voxels, expected %d', src{f, 1}, nnz(m), expected_nvox(f));
    end

    [i, ~, ~] = ind2sub(V.dim, find(m));
    xmm = V.mat(1, 1) * i + V.mat(1, 4);
    is_left = f <= 4;
    if (is_left && any(xmm > 0)) || (~is_left && any(xmm < 0))
        error('%s has voxels in the other hemisphere', src{f, 1});
    end

    lab(m) = f;
    delete(nii);

end

labels = [strcat(region_names, '_L'), strcat(region_names, '_R')];
labels_2 = [strcat(region_short, '_L'), strcat(region_short, '_R')];
labels_3 = [strcat(region_division, '_L'), strcat(region_division, '_R')];
labels_4 = [repmat({'Ins_L'}, 1, 4), repmat({'Ins_R'}, 1, 4)];
descs = [strcat(region_desc, ', left'); strcat(region_desc, ', right')];

f1 = fullfile(outdir, 'insula_quabs2026_labels_1mm.nii');
Vo = struct('fname', f1, 'dim', Vref.dim, 'dt', [spm_type('uint8') 0], 'mat', Vref.mat, ...
    'pinfo', [1; 0; 0], 'descrip', 'Quabs 2026 insula: 1-4 = I-IV left, 5-8 = I-IV right');
spm_write_vol(Vo, lab);


% Label image, 2 mm: each 2 mm voxel takes the region holding at least half
% of the eight 1 mm voxels it contains
% -------------------------------------------------------------------------

% the fMRIPrep 2 mm grid (origin -96.5) is offset by half a 1 mm voxel, so
% 2 mm voxel I spans 1 mm voxels 2I-2 and 2I-1 along each axis: pad one empty
% 1 mm slice in front and sum 2x2x2 blocks
V2ref = spm_vol(bundled_2mm);
labp = zeros(Vref.dim + 1);
labp(2:end, 2:end, 2:end) = lab;
d2 = size(labp) / 2;
votes = zeros([d2 8]);
for r = 1:8
    blk = reshape(labp == r, 2, d2(1), 2, d2(2), 2, d2(3));
    votes(:, :, :, r) = squeeze(sum(sum(sum(blk, 1), 3), 5));
end
[nmax, lab2] = max(votes, [], 4);
lab2(nmax < 4) = 0;
M2 = Vref.mat * [2 0 0 -1.5; 0 2 0 -1.5; 0 0 2 -1.5; 0 0 0 1];

if ~isequal(size(lab2), V2ref.dim) || max(abs(M2(:) - V2ref.mat(:))) > 1e-4
    error('2 mm block grid does not match the grid of %s', bundled_2mm);
end

f2 = fullfile(outdir, 'insula_quabs2026_labels_2mm.nii');
Vo2 = struct('fname', f2, 'dim', V2ref.dim, 'dt', [spm_type('uint8') 0], 'mat', M2, ...
    'pinfo', [1; 0; 0], 'descrip', 'Quabs 2026 insula, 2 mm: 1-4 = I-IV left, 5-8 = I-IV right');
spm_write_vol(Vo2, lab2);


% Atlas objects
% -------------------------------------------------------------------------

for res = [1 2]

    fn = local_tern(res == 1, f1, f2);
    atlas_obj = atlas(fn, 'mask', fn, 'noverbose', ...
        'atlas_name', sprintf('insula_quabs2026_%dmm', res), ...
        'labels', labels, 'labels_2', labels_2, 'labels_3', labels_3, 'labels_4', labels_4, ...
        'label_descriptions', descs, 'references', reference, ...
        'space_description', 'MNI152NLin2009cAsym');

    if num_regions(atlas_obj) ~= 8
        error('atlas has %d regions, expected 8', num_regions(atlas_obj));
    end

    matname = fullfile(outdir, local_tern(res == 1, 'insula_quabs2026_atlas_object.mat', 'insula_quabs2026_2mm_atlas_object.mat'));
    save(matname, 'atlas_obj');

    nv = accumarray(double(atlas_obj.dat(atlas_obj.dat > 0)), 1, [8 1])';
    fprintf('%d mm atlas: %s voxels per region (L I-IV, R I-IV)\n', res, mat2str(nv));

end


% Viewer
% -------------------------------------------------------------------------

if write_viewer

    % template, skull-stripped with the bundled template brain mask (same grid)
    Vt = spm_vol(fullfile(srcdir, template_src{1}));
    if ~isequal(Vt.dim, Vref.dim) || max(abs(Vt.mat(:) - Vref.mat(:))) > 1e-4
        error('%s is not on the grid of %s', template_src{1}, bundled_1mm);
    end
    t1 = spm_read_vols(Vt);
    brain = spm_read_vols(Vref) > 0;
    t1(~brain) = 0;
    t1 = uint8(min(255, round(255 * t1 / prctile(t1(brain), 99.5))));

    % crop everything to the brain's bounding box (+1 voxel) to keep the file small
    [bi, bj, bk] = ind2sub(Vref.dim, find(brain));
    lo = max([min(bi) min(bj) min(bk)] - 1, 1);
    hi = min([max(bi) max(bj) max(bk)] + 1, Vref.dim);
    crop = @(v) v(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
    Mc = Vref.mat * [eye(3) (lo - 1)'; 0 0 0 1];

    tmpdir = tempname; mkdir(tmpdir);
    parts = {'brain', crop(t1)};
    for r = 1:4
        parts(end+1, :) = {sprintf('r%d', r), uint8(crop(lab == r | lab == r + 4))}; %#ok<SAGROW>
    end

    js = 'window.NII={';
    for p = 1:size(parts, 1)
        js = [js sprintf('"%s": "%s"', parts{p, 1}, local_nii_b64(parts{p, 2}, Mc, tmpdir, parts{p, 1}))]; %#ok<AGROW>
        if p < size(parts, 1), js = [js ', ']; end %#ok<AGROW>
    end
    js = [js '};'];
    rmdir(tmpdir, 's');

    datafile = fullfile(outdir, 'insula_quabs2026_viewer_data.js');
    fid = fopen(datafile, 'w'); fwrite(fid, js); fclose(fid);

    % the page itself: template + these images + CanlabCore's NiiVue build
    LaBGAScore_insula_quabs2026_viewer({}, 'fname', fullfile(outdir, 'insula_quabs2026_viewer.html'), 'quabs_dir', outdir);

end

fprintf('\ndone: outputs in %s\n', outdir);


% -------------------------------------------------------------------------
% Local functions
% -------------------------------------------------------------------------

function h = local_sha256(fn)
fid = fopen(fn, 'r'); b = fread(fid, inf, '*uint8'); fclose(fid);
md = java.security.MessageDigest.getInstance('SHA-256');
d = typecast(md.digest(typecast(b, 'int8')), 'uint8');
h = lower(reshape(dec2hex(d, 2)', 1, []));
end

function nii = local_gunzip(gz)
out = gunzip(gz, tempdir);
nii = out{1};
end

function s = local_nii_b64(vol, M, tmpdir, name)
fn = fullfile(tmpdir, [name '.nii']);
V = struct('fname', fn, 'dim', size(vol), 'dt', [spm_type('uint8') 0], 'mat', M, 'pinfo', [1; 0; 0], 'descrip', name);
spm_write_vol(V, double(vol));
gzip(fn);
fid = fopen([fn '.gz'], 'r'); b = fread(fid, inf, '*uint8'); fclose(fid);
s = matlab.net.base64encode(b');
end

function v = local_tern(t, a, b)
if t, v = a; else, v = b; end
end
