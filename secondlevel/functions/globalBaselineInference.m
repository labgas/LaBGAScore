function out = globalBaselineInference(X, Y, C, opts, kind)
% globalBaselineInference  Permutation null for the cross-validated global-signal baseline.
%
%   out = globalBaselineInference(X, Y, C, opts, kind)
%
%   Gives results.AUC_global_cv (classification) or results.Q2_global_cv
%   (regression) a permutation p-value, so the global signal can be tested
%   in its own right before asking whether a multivariate pattern adds to
%   it.
%
%   The observed statistic is globalBaselineCV on the real labels, i.e. the
%   *_global_cv field itself. Unlike the model's permutation test, no quick
%   surrogate is needed: the global baseline has no inner tuning loop, so the
%   null is the SAME estimator (globalBaselineCV, same outerK and nRepeats)
%   run on permuted outcomes, and observed and null are directly comparable.
%
%   Permutation scheme, matching each pipeline's own test:
%     'classify'  labels permuted freely. Covariates are regressed out of the
%                 global feature inside every training fold, so this is the
%                 Kennedy scheme used by PLSDA/ENet.
%     'regress'   Freedman-Lane, as in PLSR: the residuals of Y after
%                 nuisance regression are permuted and the fitted nuisance
%                 part is added back. Without covariates this is ordinary
%                 permutation of Y.
%
%   Inputs
%     X, Y, C, kind as for globalBaselineCV
%     opts  reads .nPerm, .seed, .outerK, .nRepeats, .globalFun, .globalWeights
%
%   Output (struct)
%     'classify': .allpermAUC [nPerm x 1], .allpermAUC_PR [nPerm x 1]
%     'regress' : .allpermQ2  [nPerm x 1]
%
%   p-values are computed by the caller as (sum(perm >= observed) + 1) /
%   (nValid + 1), the same formula the model's permutation_p uses.
%
%   Random numbers come from setParforStream(opts.seed, 5e6, i): a substream
%   range no other stage uses (1e6 repeats, 2e6 model permutations, 3e6
%   bootstrap, 4e6 learning curve), so adding this step changes no existing
%   result.
%
%   See also globalBaselineCV, globalBootstrapOOB, computeGlobalFeature, setParforStream.

n = numel(Y);
Y = Y(:);
isClass = strcmpi(kind,'classify');

if isClass || isempty(C)
    Yhat = zeros(n,1);
    Ry   = Y;
else
    [Ry, ~] = residualizeFold(Y, [], C, []);
    Yhat    = Y - Ry;
end

perm1 = nan(opts.nPerm,1);
perm2 = nan(opts.nPerm,1);

parfor i = 1:opts.nPerm
    setParforStream(opts.seed, 5e6, i);
    if isClass
        yp = Y(randperm(n));
    else
        yp = Yhat + Ry(randperm(n));
    end
    [perm1(i), perm2(i)] = quietGlobalCV(X, yp, C, opts, kind);
end

if isClass
    out.allpermAUC    = perm1;
    out.allpermAUC_PR = perm2;
else
    out.allpermQ2 = perm1;
end

end


function [s1, s2] = quietGlobalCV(X, Y, C, opts, kind)
% globalBaselineCV with the logistic-fit warnings silenced: on permuted
% labels separation and iteration-limit warnings are expected and would
% otherwise flood the log nPerm x nRepeats x outerK times.

ws = warning;
cleanup = onCleanup(@() warning(ws));
warning('off','stats:glmfit:PerfectSeparation');
warning('off','stats:glmfit:IterationLimit');
warning('off','stats:glmfit:BadScaling');

g = globalBaselineCV(X, Y, C, opts, kind);

if strcmpi(kind,'classify')
    s1 = g.AUC;
    s2 = g.AUC_PR;
else
    s1 = g.Q2;
    s2 = NaN;
end

end
