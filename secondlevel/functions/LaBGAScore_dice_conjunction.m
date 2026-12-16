function [res, conj] = LaBGAScore_dice_conjunction(tA, tB, varargin)
% LaBGAScore_dice_conjunction  Signed Dice and conjunction of two t-maps over a range of thresholds.
%
%   [res, conj] = LaBGAScore_dice_conjunction(tA, tB)
%   [res, conj] = LaBGAScore_dice_conjunction(tA, tB, 'p_unc', [.05 .01], 'q_fdr', .05, ...
%                     'prop', [.01 .05 .10], 'fweA', pfweA, 'fweB', pfweB, 'p_fwe', [.05 .01])
%
%   Thresholds two statistic_image t-maps in several ways and, at every
%   threshold, computes the Dice overlap of their suprathreshold voxels and
%   their conjunction. Overlap is SIGNED: a voxel counts only if it is
%   suprathreshold in both maps WITH THE SAME SIGN. dice_statistic_image
%   alone ignores the sign, so it is called here with explicit signed masks.
%
%       Dice = 2 * |A ∩ B| / (|A| + |B|)
%
%   reported for positive voxels, negative voxels, and both ("both": A and B
%   are all suprathreshold voxels of each map; the overlap is the voxels
%   suprathreshold in both with the same sign).
%
%   The conjunction is CanlabCore's @statistic_image/conjunction (indicator
%   type, both directions). Thresholding each map at alpha and intersecting
%   is the valid test of "significant in both" (the conjunction null,
%   Nichols et al. 2005, NeuroImage 25:653): every conjunction voxel is
%   significant at that alpha in each map. It is NOT a test that the maps
%   are similar - Dice describes that, without inference.
%
% INPUTS
%   tA, tB   statistic_image objects holding ONE t-map each, in the same
%            space, with p-values in .p (as regress() returns them).
%
% OPTIONAL NAME-VALUE PAIRS
%   'p_unc'   uncorrected two-sided p thresholds (strict p < thr), default [.05 .01 .005 .001]
%   'q_fdr'   FDR q levels, Benjamini-Hochberg over the analysed voxels, applied
%             to each map separately (p <= the BH cut-off), default .05
%   'prop'    proportional thresholds: the top fraction of analysed voxels by
%             |t| in EACH map, default [.01 .05 .10]. Same voxel count in both
%             maps, so Dice no longer depends on the two maps' power (e.g.
%             unequal group sizes), only on where the strongest effects lie.
%   'fweA', 'fweB'  FWE-corrected p-value vectors (e.g. TFCE tfce_info.p_FWE),
%             one per voxel of tA.dat / tB.dat. The sign comes from the t-map.
%   'p_fwe'   FWE thresholds (strict <), default [.05 .01]; used only when
%             fweA and fweB are given
%   'mask'    logical vector over the voxels of tA.dat: analyse these voxels
%             only (default: voxels where both t-maps are finite and non-zero)
%   'labels'  {'A','B'} names used in the output table
%
% OUTPUTS
%   res   table, one row per threshold x direction: family, threshold, label,
%         direction ('pos'/'neg'/'both'), nA, nB, nOverlap, Dice, nConj (the
%         conjunction voxel count, which must equal nOverlap - checked).
%         Dice is NaN when neither map has a suprathreshold voxel.
%   conj  struct array, one element per threshold: family, threshold, label,
%         sigA, sigB (signed: +1/-1/0 per voxel), and img, the conjunction as
%         a statistic_image with .dat = +1/-1 on conjunction voxels, 0 elsewhere.
%
% See also dice_statistic_image, dice_statistic_image_by_roi, conjunction.
%
% -------------------------------------------------------------------------
% author: Lukas Van Oudenhove, KU Leuven
% date:   December, 2026
% -------------------------------------------------------------------------
% LaBGAScore_dice_conjunction.m         v1.0
% last modified: 2026/12/16
% -------------------------------------------------------------------------

%% options
opt.p_unc  = [.05 .01 .005 .001];
opt.q_fdr  = .05;
opt.prop   = [.01 .05 .10];
opt.fwea   = [];
opt.fweb   = [];
opt.p_fwe  = [.05 .01];
opt.mask   = [];
opt.labels = {'A','B'};

for i = 1:2:numel(varargin)
    key = lower(varargin{i});
    if ~isfield(opt, key)
        error('LaBGAScore_dice_conjunction:unknownOption', 'Unknown option: %s', varargin{i});
    end
    opt.(key) = varargin{i+1};
end

%% checks
if ~isa(tA, 'statistic_image') || ~isa(tB, 'statistic_image')
    error('LaBGAScore_dice_conjunction:inputType', 'tA and tB must be statistic_image objects.');
end
if size(tA.dat, 2) ~= 1 || size(tB.dat, 2) ~= 1
    error('LaBGAScore_dice_conjunction:oneImage', 'tA and tB must hold one image each (use get_wh_image).');
end
if size(tA.dat, 1) ~= size(tB.dat, 1) || compare_space(tA, tB)
    error('LaBGAScore_dice_conjunction:space', 'tA and tB are not in the same space (%d vs %d voxels).', ...
        size(tA.dat, 1), size(tB.dat, 1));
end
if isempty(tA.p) || isempty(tB.p) || ~isnumeric(tA.p) || ~isnumeric(tB.p)
    error('LaBGAScore_dice_conjunction:noP', 'tA and tB need numeric p-values in .p.');
end

t1 = double(tA.dat(:));  t2 = double(tB.dat(:));
p1 = double(tA.p(:));    p2 = double(tB.p(:));
nv = numel(t1);
if numel(p1) ~= nv || numel(p2) ~= nv
    error('LaBGAScore_dice_conjunction:pSize', '.p has %d / %d elements, .dat %d voxels.', numel(p1), numel(p2), nv);
end

if isempty(opt.mask)
    inmask = isfinite(t1) & isfinite(t2) & t1 ~= 0 & t2 ~= 0;
else
    inmask = logical(opt.mask(:));
    if numel(inmask) ~= nv, error('LaBGAScore_dice_conjunction:mask', 'mask has %d elements, the maps %d voxels.', numel(inmask), nv); end
end
nin = sum(inmask);

do_fwe = ~isempty(opt.fwea) && ~isempty(opt.fweb);
if do_fwe && (numel(opt.fwea) ~= nv || numel(opt.fweb) ~= nv)
    error('LaBGAScore_dice_conjunction:fwe', 'fweA/fweB have %d/%d elements, the maps %d voxels.', ...
        numel(opt.fwea), numel(opt.fweb), nv);
end

%% thresholds: {family, value, label, sig1 (logical), sig2 (logical)}
th = {};
for v = opt.p_unc(:)'
    th(end+1, :) = {'unc', v, sprintf('p < %g unc.', v), p1 < v, p2 < v}; %#ok<AGROW>
end
for v = opt.q_fdr(:)'
    th(end+1, :) = {'fdr', v, sprintf('FDR q < %g', v), bh_sig(p1, inmask, v), bh_sig(p2, inmask, v)}; %#ok<AGROW>
end
if do_fwe
    for v = opt.p_fwe(:)'
        th(end+1, :) = {'fwe', v, sprintf('TFCE p_FWE < %g', v), double(opt.fwea(:)) < v, double(opt.fweb(:)) < v}; %#ok<AGROW>
    end
end
for v = opt.prop(:)'
    th(end+1, :) = {'prop', v, sprintf('top %g%% |t|', 100*v), top_sig(t1, inmask, v), top_sig(t2, inmask, v)}; %#ok<AGROW>
end

%% Dice and conjunction per threshold
dirs = {'pos', 'neg', 'both'};
nrow = size(th, 1) * numel(dirs);
family = cell(nrow, 1); threshold = zeros(nrow, 1); label = cell(nrow, 1); direction = cell(nrow, 1);
nA = zeros(nrow, 1); nB = zeros(nrow, 1); nOverlap = zeros(nrow, 1); Dice = zeros(nrow, 1); nConj = zeros(nrow, 1);
conj = struct('family', {}, 'threshold', {}, 'label', {}, 'sigA', {}, 'sigB', {}, 'img', {});

row = 0;
for k = 1:size(th, 1)
    s1 = th{k, 4}(:) & inmask & isfinite(t1);
    s2 = th{k, 5}(:) & inmask & isfinite(t2);
    sgn1 = sign(t1) .* s1;   % +1 / -1 / 0
    sgn2 = sign(t2) .* s2;

    % conjunction (CanlabCore), indicator type, both directions
    siA = tA; siA.dat = t1; siA.sig = s1;
    siB = tB; siB.dat = t2; siB.sig = s2;
    c = conjunction(siA, siB, 0, 'indicator');
    cdat = double(c.dat(:)) .* logical(c.sig(:));
    cimg = tA; cimg.dat = cdat; cimg.sig = cdat ~= 0;
    cimg.p = ones(nv, 1); cimg.p(cdat ~= 0) = 0;   % numeric, so write() works; not a p-value
    cimg.dat_descrip = sprintf('conjunction %s & %s, %s (+1/-1)', opt.labels{1}, opt.labels{2}, th{k, 3});

    conj(k).family = th{k, 1}; conj(k).threshold = th{k, 2}; conj(k).label = th{k, 3};
    conj(k).sigA = sgn1; conj(k).sigB = sgn2; conj(k).img = cimg;

    for d = 1:numel(dirs)
        switch dirs{d}
            case 'pos',  mA = sgn1 > 0;  mB = sgn2 > 0;  ov = mA & mB;           nc = sum(cdat > 0);
            case 'neg',  mA = sgn1 < 0;  mB = sgn2 < 0;  ov = mA & mB;           nc = sum(cdat < 0);
            case 'both', mA = sgn1 ~= 0; mB = sgn2 ~= 0; ov = mA & (sgn1 == sgn2); nc = sum(cdat ~= 0);
        end
        if strcmp(dirs{d}, 'both')
            % signed agreement over both directions: |A| and |B| are all
            % suprathreshold voxels, the overlap only those with the same sign.
            % dice_statistic_image would count opposite-sign overlap, so the
            % counts are used directly (equal to pos + neg overlaps).
            dval = dice_from_counts(sum(mA), sum(mB), sum(ov));
        else
            dval = dice_statistic_image(tA, tB, 'binary_mask', {mA, mB});
        end
        row = row + 1;
        family{row} = th{k, 1}; threshold(row) = th{k, 2}; label{row} = th{k, 3}; direction{row} = dirs{d};
        nA(row) = sum(mA); nB(row) = sum(mB); nOverlap(row) = sum(ov); Dice(row) = dval; nConj(row) = nc;
        if nc ~= sum(ov)
            error('LaBGAScore_dice_conjunction:conjCheck', ...
                'Conjunction (%d voxels) disagrees with the signed overlap (%d) at %s, %s.', nc, sum(ov), th{k, 3}, dirs{d});
        end
    end
end

res = table(family, threshold, label, direction, nA, nB, nOverlap, Dice, nConj);
res.Properties.Description = sprintf('%s vs %s, %d analysed voxels', opt.labels{1}, opt.labels{2}, nin);
res.Properties.UserData = struct('labels', {opt.labels}, 'n_voxels', nin);

end


function d = dice_from_counts(a, b, o)
if a + b == 0, d = NaN; else, d = 2 * o / (a + b); end
end


function s = bh_sig(p, inmask, q)
% Benjamini-Hochberg over the analysed voxels: significant where p <= the cut-off.
s = false(size(p));
pv = p(inmask & isfinite(p));
if isempty(pv), return, end
ps = sort(pv);
m = numel(ps);
k = find(ps <= (1:m)' / m * q, 1, 'last');
if isempty(k), return, end
s = inmask & p <= ps(k);
end


function s = top_sig(t, inmask, frac)
% The top fraction of analysed voxels by |t|.
s = false(size(t));
idx = find(inmask & isfinite(t));
k = round(frac * numel(idx));
if k < 1, return, end
[~, ord] = sort(abs(t(idx)), 'descend');
s(idx(ord(1:k))) = true;
end
