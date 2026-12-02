function stat = globalBootstrapOOB(gf, Y, C, idxBoot, kind, doResidualizeY)
% globalBootstrapOOB  Out-of-bag bootstrap statistic of the global-signal baseline.
%
%   stat = globalBootstrapOOB(gf, Y, C, idxBoot, kind)
%   stat = globalBootstrapOOB(gf, Y, C, idxBoot, kind, doResidualizeY)
%
%   The global-signal counterpart of bootstrapOOB_PLSDA / _ENet / _PLSR. It
%   takes the bootstrap draw idxBoot that the model's bootstrapOOB_* call
%   returned as its second output, so the model and the global baseline are
%   evaluated on the SAME resample and out-of-bag subjects. Their per-draw
%   difference is then a paired bootstrap distribution of
%   (model - global).
%
%   Inputs
%     gf       [n x 1] global feature (computeGlobalFeature)
%     Y        [n x 1] outcome (binary 0/1 for 'classify', continuous for 'regress')
%     C        [n x c] covariates, or []
%     idxBoot  [n x 1] in-bag indices drawn with replacement; [] gives NaN
%     kind     'classify' (returns ROC AUC) | 'regress' (returns Q2)
%     doResidualizeY  (default false) 'regress' only: also residualize Y on C
%              in-bag, as PLSR does with opts.residualizeY = true (partial Q2)
%
%   The model is the one globalBaselineCV uses: covariates are regressed out
%   of gf on the in-bag rows only (duplicates included, as in bootstrapOOB_*),
%   then a logistic (classify) or linear (regress) model on the residualised
%   feature is fit in-bag and scored out-of-bag. Q2 uses the in-bag mean as
%   the reference, as bootstrapOOB_PLSR does. No random numbers are drawn, so
%   calling this inside the model's bootstrap loop leaves the model's own
%   bootstrap results unchanged.
%
%   See also globalBaselineCV, globalBaselineInference, computeGlobalFeature.

stat = NaN;

if nargin < 6 || isempty(doResidualizeY)
    doResidualizeY = false;
end

if isempty(idxBoot)
    return
end

n = numel(Y);
gf = gf(:);

inBag = false(n,1);
inBag(idxBoot) = true;
oob = ~inBag;

if sum(oob) < 2
    return
end

ytr = Y(idxBoot);
yte = Y(oob);

isClass = strcmpi(kind,'classify');

if isClass && (numel(unique(ytr)) < 2 || numel(unique(yte)) < 2)
    return
end

Ctr = []; Cte = [];
if ~isempty(C)
    Ctr = C(idxBoot,:);
    Cte = C(oob,:);
end

[gtr, gte] = residualizeFold(gf(idxBoot), gf(oob), Ctr, Cte);
if ~isClass
    [ytr, yte] = residualizeY(ytr, yte, Ctr, Cte, doResidualizeY);
end

if std(gtr) == 0
    return
end

ws = warning;
cleanup = onCleanup(@() warning(ws));
warning('off','stats:glmfit:PerfectSeparation');
warning('off','stats:glmfit:IterationLimit');
warning('off','stats:glmfit:BadScaling');

try
    if isClass
        mdl = fitglm(gtr, ytr, 'Distribution','binomial');
        sc  = predict(mdl, gte);
        if numel(unique(sc)) < 2 || ~all(isfinite(sc))
            return
        end
        [~,~,~,stat] = perfcurve(yte, sc, 1);
    else
        mdl  = fitlm(gtr, ytr);
        yhat = predict(mdl, gte);
        d    = sum((yte - mean(ytr)).^2);
        if d <= 0
            return
        end
        stat = 1 - sum((yte - yhat).^2) / d;
    end
catch
    stat = NaN;
end

end
