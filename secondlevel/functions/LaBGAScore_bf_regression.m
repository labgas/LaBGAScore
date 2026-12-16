function [bf2ln, info] = LaBGAScore_bf_regression(t, X, varargin)
% LaBGAScore_bf_regression  JZS Bayes factors for the coefficients of a GLM, from their t-values
%
% [bf2ln, info] = LaBGAScore_bf_regression(t, X)
% [bf2ln, info] = LaBGAScore_bf_regression(t, X, 'N', N, 'r', r)
%
% Converts the t-value of each regressor of a (voxel-, parcel- or ROI-wise) GLM
% into a default JZS Bayes factor, 2*ln(BF10), using the information that
% regressor actually carries in the design. Replaces CanlabCore's
% estimateBayesFactor(t_obj, 't') for regression output, which treats EVERY
% t-value as a ONE-SAMPLE t-test on all N observations. That is right for the
% intercept of a model with centred covariates, and wrong for a between-subject
% regressor: for a group effect with n1 and n2 subjects the information is set
% by n1*n2/N, not N, so the one-sample formula overstates the evidence a null
% result can give (proj_cfs model_2c_IOM, 23 vs 47: floor BF10 0.131 instead
% of 0.259) and slightly understates evidence for an effect.
%
% METHOD
%   For regressor j, x_j is residualised on all other columns of X (intercept
%   and covariates). Its effective sample size is
%       n_eff = sum(x_res.^2) / c^2
%   where c sets the scale of the standardised effect delta = beta*c/sigma, on
%   which the Cauchy(0, r) prior is placed:
%     constant column (intercept)  c = its value        delta = mean/sigma,
%                                                       the one-sample test
%     binary column (2 values)     c = |difference|     delta = Cohen's d,
%                                                       the two-sample test
%     continuous column            c = SD(x_j)          delta = standardised slope
%   With df = n - rank(X), the Bayes factor is the JZS integral of Rouder et
%   al. (2009, eq. 1, there for v = N - 1) with N -> n_eff and v -> df:
%     BF01 = (1+t^2/v)^(-(v+1)/2) / Int (1+n_eff g r^2)^(-1/2)
%            (1+t^2/((1+n_eff g r^2) v))^(-(v+1)/2) (2pi)^(-1/2) g^(-3/2) e^(-1/(2g)) dg
%   It reproduces t1smpbf(t, N, r) exactly for X = ones(N,1), and the
%   two-sample JZS test (Rouder et al. 2009; JASP/BayesFactor ttestBF with
%   rscale = r) for X = [group ones].
%
% LIMITS (documented, not handled)
%   - Robust (IRLS) t-values are treated as OLS t-values.
%   - Where a voxel/parcel has fewer observations than X has rows (N < n),
%     n_eff is scaled by N/n and df reduced by n - N; exact only if the
%     missing observations are representative of the design.
%
% INPUTS
%   t   [V x P] t-values, one column per column of X, in the same order
%       (regress() returns them in obj.X order with the intercept last; pass
%       regress()'s out.X).
%   X   [n x P] the design matrix the t-values came from, intercept included.
%
% OPTIONAL (name-value)
%   'N'      [V x 1] observations per voxel/parcel (default n for all)
%   'r'      Cauchy prior scale (default sqrt(2)/2, the JASP/BayesFactor and
%            t1smpbf default)
%   'scale'  1 x P cell overriding the automatic per-column scale:
%            'auto' (default), 'intercept', 'binary', 'sd', or a number c
%   'tstep'  grid step in |t| for interpolation (default 0.005)
%
% OUTPUTS
%   bf2ln  [V x P] 2*ln(BF10) (Kass & Raftery scale: +-2.2 ~ BF 3, +-4.6 ~ BF
%          10). Positive = evidence for an effect, negative = for the null.
%          0 where t is NaN or N <= rank(X) + 1.
%   info   struct: .type, .c, .n_eff, .df, .r, and .floor_bf10 (the smallest
%          BF10 reachable, at t = 0, with all n observations) per column
%
% EXAMPLE
%   rs = regress(obj, 1, 'unc', 'nodisplay');     % obj.X = group (+1/-1)
%   bf = LaBGAScore_bf_regression(double(rs.t.dat), rs.X);
%
% REFERENCES
%   Rouder JN, Speckman PL, Sun D, Morey RD, Iverson G (2009). Bayesian t tests
%     for accepting and rejecting the null hypothesis. Psychon Bull Rev 16:225-37.
%   Liang F, Paulo R, Molina G, Clyde MA, Berger JO (2008). Mixtures of g priors
%     for Bayesian variable selection. JASA 103:410-23.
%
% See also: estimateBayesFactor, t1smpbf, regress, robfit_parcelwise
%
% -------------------------------------------------------------------------
% LaBGAScore_bf_regression.m                  v1.0
% -------------------------------------------------------------------------
% date: 16 December 2026, Lukas Van Oudenhove (with Claude Code)
% v1.0  first version; replaces estimateBayesFactor(t,'t') in prep_3a
% -------------------------------------------------------------------------

p = inputParser;
p.addParameter('N', [], @(x) isempty(x) || isnumeric(x));
p.addParameter('r', sqrt(2)/2, @(x) isscalar(x) && x > 0);
p.addParameter('scale', {}, @iscell);
p.addParameter('tstep', 0.005, @(x) isscalar(x) && x > 0);
p.parse(varargin{:});
r = p.Results.r;

t = double(t);
X = double(X);
[n, P] = size(X);
if size(t, 2) ~= P
    error('LaBGAScore_bf_regression:size', 't has %d columns, X has %d: pass one t-map per column of X, in X''s order.', size(t, 2), P);
end
if any(~isfinite(X(:)))
    error('LaBGAScore_bf_regression:X', 'X contains NaN or Inf.');
end
V = size(t, 1);
Nv = p.Results.N;
if isempty(Nv), Nv = n * ones(V, 1); end
Nv = double(Nv(:));
if numel(Nv) ~= V
    error('LaBGAScore_bf_regression:N', 'N has %d elements, t has %d rows.', numel(Nv), V);
end
if any(Nv > n)
    error('LaBGAScore_bf_regression:N', 'N exceeds the number of rows of X (%d).', n);
end
rk = rank(X);
if rk < P
    error('LaBGAScore_bf_regression:rank', 'X is rank deficient (rank %d, %d columns).', rk, P);
end

scale = p.Results.scale;
if isempty(scale), scale = repmat({'auto'}, 1, P); end
if numel(scale) ~= P
    error('LaBGAScore_bf_regression:scale', '''scale'' needs one entry per column of X.');
end

info = struct('type', {cell(1, P)}, 'c', nan(1, P), 'n_eff', nan(1, P), 'df', n - rk, 'r', r, 'floor_bf10', nan(1, P));

for j = 1:P
    x = X(:, j);
    others = X(:, setdiff(1:P, j));
    ux = unique(x);
    s = scale{j};
    if ischar(s) && strcmp(s, 'auto')
        if numel(ux) == 1,     s = 'intercept';
        elseif numel(ux) == 2, s = 'binary';
        else,                  s = 'sd';
        end
    end
    if isnumeric(s)
        c = s; type = 'user';
    else
        switch s
            case 'intercept', c = abs(ux(1));         type = 'intercept';
            case 'binary',    c = abs(diff(ux(1:2))); type = 'binary';
            case 'sd',        c = std(x);              type = 'sd';
            otherwise, error('LaBGAScore_bf_regression:scale', 'Unknown scale ''%s''.', s);
        end
    end
    if ~(c > 0)
        error('LaBGAScore_bf_regression:scale', 'Column %d: scale c = %g.', j, c);
    end
    if isempty(others)
        xres = x;
    else
        xres = x - others * (others \ x);
    end
    info.type{j} = type;
    info.c(j) = c;
    info.n_eff(j) = sum(xres .^ 2) / c ^ 2;
    info.floor_bf10(j) = exp(local_logbf10(0, info.n_eff(j), info.df, r));
end

% Evaluate on a |t| grid per distinct N, then interpolate (BF depends on |t| only)
bf2ln = zeros(V, P);
ok_t = isfinite(t);
uN = unique(Nv(Nv > rk + 1));
for iN = 1:numel(uN)
    rows = Nv == uN(iN);
    df_v = uN(iN) - rk;
    for j = 1:P
        sel = rows & ok_t(:, j);
        if ~any(sel), continue; end
        at = abs(t(sel, j));
        neff_v = info.n_eff(j) * uN(iN) / n;
        tg = (0:p.Results.tstep:(max(at) + p.Results.tstep))';
        lg = arrayfun(@(tt) local_logbf10(tt, neff_v, df_v, r), tg);
        bf2ln(sel, j) = 2 * interp1(tg, lg, at, 'pchip');
    end
end

end % main function


function lbf = local_logbf10(t, neff, v, r)
% log BF10 of the JZS t-test with effective n neff and df v; stable for large t
logden = -(v + 1) / 2 * log1p(t ^ 2 / v);
logF = @(g) -0.5 * log1p(neff .* g .* r ^ 2) ...
    - (v + 1) / 2 .* log1p(t ^ 2 ./ ((1 + neff .* g .* r ^ 2) .* v)) ...
    - 0.5 * log(2 * pi) - 1.5 .* log(g) - 1 ./ (2 .* g) - logden;
% integrate over u = log g around the mode (finite limits: the integrand
% vanishes like exp(-exp(-u)/2) below and like exp(-u) above)
gg = logspace(-8, 10, 4000);
[m, im] = max(logF(gg));
u0 = log(gg(im));
I = integral(@(u) exp(logF(exp(u)) - m + u), u0 - 40, u0 + 60, 'Waypoints', u0 + (-5:5), 'RelTol', 1e-10, 'AbsTol', 1e-14);
lbf = m + log(I);
end
