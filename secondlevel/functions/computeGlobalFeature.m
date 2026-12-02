function gf = computeGlobalFeature(X, opts)
% computeGlobalFeature  Per-subject global summary for the global-signal baseline.
%
%   gf = computeGlobalFeature(X, opts)
%
%   Returns one value per subject ([n x 1]) summarising that subject's row of
%   X. The PLSDA, ENet and PLSR pipelines use it as the single predictor of
%   their global-signal baseline (results.*_global, results.*_global_cv and
%   the global permutation/bootstrap fields).
%
%   opts.globalFun selects the summary (case-insensitive):
%     'mean'      unweighted mean across the p features (default). Every
%                 feature counts equally, whatever its size.
%     'median'    median across the p features.
%     'weighted'  weighted mean X*w/sum(w), with w = opts.globalWeights:
%                 [p x 1] (or [1 x p]), finite, non-negative, not all zero.
%                 With w = the voxel count of each parcel/ROI this is the
%                 volume-weighted whole-brain value, i.e. the closest match to
%                 a single whole-brain VOI.
%     function handle @(X) -> [n x 1], for anything else.
%
%   Any other value is an error. Before 2026-12-02 an unrecognised name (for
%   example the typo 'medain') silently fell back to the mean.
%
%   The summary is computed row by row: each subject's value depends only on
%   that subject's own features, so computing it once on the full matrix
%   introduces no leakage across cross-validation folds.
%
%   See also globalBaselineCV, globalBaselineInference, globalBootstrapOOB.

[n, p] = size(X);

if ~isfield(opts,'globalFun') || isempty(opts.globalFun)
    opts.globalFun = 'mean';
end

if isa(opts.globalFun,'function_handle')

    gf = opts.globalFun(X);

elseif ischar(opts.globalFun) || isstring(opts.globalFun)

    switch lower(char(opts.globalFun))
        case 'mean'
            gf = mean(X,2);
        case 'median'
            gf = median(X,2);
        case 'weighted'
            if ~isfield(opts,'globalWeights') || isempty(opts.globalWeights)
                error('computeGlobalFeature:noWeights', ...
                    'opts.globalFun = ''weighted'' needs opts.globalWeights ([p x 1], e.g. voxel counts).');
            end
            w = double(opts.globalWeights(:));
            if numel(w) ~= p
                error('computeGlobalFeature:weightLength', ...
                    'opts.globalWeights has %d elements but X has %d features (columns).', numel(w), p);
            end
            if any(~isfinite(w)) || any(w < 0) || sum(w) <= 0
                error('computeGlobalFeature:badWeights', ...
                    'opts.globalWeights must be finite and non-negative, and not all zero.');
            end
            gf = X * (w / sum(w));
        otherwise
            error('computeGlobalFeature:unknownGlobalFun', ...
                'Unknown opts.globalFun ''%s''. Use ''mean'', ''median'', ''weighted'' or a function handle.', ...
                char(opts.globalFun));
    end

else
    error('computeGlobalFeature:badGlobalFun', ...
        'opts.globalFun must be ''mean'', ''median'', ''weighted'' or a function handle.');
end

gf = gf(:);

if numel(gf) ~= n
    error('computeGlobalFeature:badSize', ...
        'The global feature has %d values; expected one per subject (%d).', numel(gf), n);
end

end
