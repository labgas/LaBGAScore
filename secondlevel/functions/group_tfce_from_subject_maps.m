function [tfce_dat, p_img, info] = group_tfce_from_subject_maps( ...
   fmri_dat_subj, design, group, covariates, nPerm, varargin)
% group_tfce_from_subject_maps  Group-level TFCE permutation inference.
%
% Group-level TFCE permutation inference starting from subject-level
% contrast images, with optional Freedman-Lane covariate control.
%
% Uses classic TFCE (Smith & Nichols 2009) via tfce_volume. Earlier versions
% called pTFCE, a different algorithm, and did so with mismatched arguments.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
% fmri_dat_subj : fmri_data_st
%  - dat = [nVox × nSubj] subject-level con images
%
% design : char
%  - 'onesample'  : one-sample / paired design (sign-flip permutations)
%  - 'twosample'  : two independent groups (label exchange permutations)
%  - 'regression' : slope of ONE predictor, continuous or binary (residual
%                   permutation, predictor held fixed). With covariates,
%                   'twosample' is run as 'regression' with a 0/1 group
%                   predictor (see the 2026-12-16 note in the code).
%
% group : [] or [nSubj × 1]
%  - [] for 'onesample'
%  - group labels for 'twosample'
%  - the predictor for 'regression' (continuous, or binary for an adjusted
%    group difference). The statistic is the OLS t
%    of its slope in  Y ~ 1 + predictor + covariates,  i.e. the same t as an
%    unweighted regress() on that design. A prep_3a run with robust
%    regression therefore reports a slightly different t-map beside it.
%
% covariates : [] or [nSubj × nCov]
%  - nuisance covariates to control (Freedman–Lane)
%  - do NOT include a column of ones; the intercept is handled per design
%    (see "Nuisance model" below)
%
% nPerm : scalar integer
%  - number of permutations
%
% OPTIONAL NAME–VALUE PAIRS
%  'H'       : TFCE height exponent (default = 2)
%  'E'       : TFCE extent exponent (default = 0.5)
%  'conn'    : connectivity, 6 | 18 | 26 (default = 26)
%
%  These are the real Smith & Nichols TFCE parameters and now actually control
%  the transform. Under the previous pTFCE-based implementation they did not:
%  pTFCE has no H or E parameter, and these values were silently landing in its
%  resel-count and voxel-count slots, while 'conn' never reached it at all.
%  'sidedness': 'one' (default) or 'two'
%  'tail'    : 'pos' or 'neg' (only if sidedness = 'one')
%  'parallel' : true (default) or false
%  'seed'     : base RNG seed for the permutation null. The loop below is a
%               parfor, so a client-side rng() does NOT reach it; the seed is
%               applied per iteration via setParforStream. If omitted, one is
%               drawn and returned in info.seed - the run stays random, but can
%               be reproduced exactly by passing that seed back.
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
% tfce_dat : fmri_data_st
%  - TFCE-transformed group map, SIGNED by the direction of the effect (since
%    2026-12-17): with 'sidedness' 'two' it is sign(t) .* TFCE, with 'one' and
%    'tail' 'neg' it is -TFCE ('twosample': positive = the higher group code
%    has the higher value; the tails themselves keep their old meaning). Use it for display, regions and tables;
%    significance comes from p_img / info.p_FWE, which use the unsigned TFCE.
%
% p_img : statistic_image (type 'p')
%  - voxelwise TFCE permutation p-values, UNCORRECTED. Counted against each
%    voxel's own permutation distribution, so they still need correcting for
%    multiple comparisons - FDR downstream, or info.p_FWE below.
%
% info : struct
%  - TFCE_real : the observed TFCE, UNSIGNED (two-sided: max of TFCE(+t)
%    and TFCE(-t)); inference is done on this
%  - t_real : the observed statistic map (t), same voxel order (since
%    2026-12-17); sign(t_real) is the direction of the effect. For
%    'twosample' positive means the group with the HIGHER code has the
%    higher value, as the slope of a GLM on the group code
%  - TFCE_null
%  - TFCE_real_max
%  - TFCE_null_max
%  - p_TFCE_global
%  - p_FWE : voxelwise FWE-corrected p, the standard TFCE correction of
%    Smith & Nichols 2009. Each voxel's observed TFCE is counted against the
%    distribution of the MAXIMUM TFCE over the brain per permutation, so a
%    single threshold controls the familywise error rate across all voxels:
%        p_FWE(v) = ( #{ null_max >= TFCE_real(v) } + 1 ) / (nPerm + 1)
%    Resolution is bounded below by 1/(nPerm+1), so nPerm caps how small a
%    corrected p can be: 1000 permutations cannot go below ~1e-3.
%  - nuisance_rank : effective rank of the nuisance model (0 if none)
%  - design : the design actually run (regression for twosample with covariates)
%  - tfce_dh : integration step shared by the observed map and every permutation
%
% -------------------------------------------------------------------------
% NUISANCE MODEL (why there is no intercept column)
% -------------------------------------------------------------------------
% The nuisance model must contain the nuisance and NOTHING ELSE. For
% 'onesample' the effect of interest IS the intercept (the group mean), so
% putting a column of ones in the nuisance design removes the effect into
% Y_hat, and Freedman-Lane then adds it back into every permuted dataset.
% The null ends up carrying the real effect and the test cannot reject.
%
% Covariates are therefore mean-centered and regressed out WITHOUT an
% intercept column, via residualizeFold. Centering makes them orthogonal to
% the constant vector, so the group mean stays in the residuals where the
% sign-flip null can act on it. The same treatment is used for 'twosample',
% where the grand mean is irrelevant because it cancels in a difference of
% means.
%
% -------------------------------------------------------------------------
% CALIBRATION
% -------------------------------------------------------------------------
% Checked against synthetic data with a known answer: n = 40 subjects, 200
% voxels, one covariate explaining about a third of the variance, 200
% datasets, 200 sign-flips or permutations each. Nominal alpha 0.05 has a
% 95% interval of [0.020 0.080] at that number of datasets.
%
%                     false positives     mean p      power
%   one-sample            0.055            0.502       1.00
%   two-sample            0.040            0.532       1.00
%
% Design 'regression' (added 2026-10-27), same criterion - global
% max-statistic p < .05 - on n = 40, a 179-voxel sphere, 100 permutations,
% predictor x ~ N(0,1), covariate correlated r = .5 with x and carrying a
% strong centred effect:
%
%                                            datasets   rejections   mean p
%   null, no covariate                          200        0.050      0.476
%   null, covariate                             800        0.048      0.491
%   true slope 0.5, covariate                   200        1.000      0.010
%   null, covariate present but NOT passed      200        0.870      0.029
%
% The last row shows the covariate handling does real work: leave the
% covariate out and its effect, correlated with x, is read as an x effect.
% The OLS t-map matches regress() (non-robust) to 2e-15.
%
% For comparison, the code this replaced scored 0.000 / 0.972 / 0.00 for
% 'onesample' (the test could never reject) and 0.060 / 0.475 / 0.10 for
% 'twosample' (almost no power, because its permutation was degenerate).
%
% Constructing the null correctly is subtler than it looks and is worth
% recording. The covariate-adjusted mean is only zero if the covariate effect
% is generated around the covariate's own mean:
%     Y_i = b*(cv_i - mean(cv)) + e_i        <- null for the adjusted mean
%     Y_i = b*cv_i + e_i                     <- NOT null: the adjusted mean
%                                               is b*mean(cv), nonzero in any
%                                               finite sample
% Validating against the second form makes every scheme look broken, because
% the data really does carry an effect.
%

% ============================================================
% Defaults
% ============================================================
H = 2;
E = 0.5;
conn = 26;
sidedness = 'one';
tail = 'pos';
use_parallel = true;
seed = [];              % base RNG seed; [] draws one and records it in info.seed

for i = 1:2:numel(varargin)
   switch lower(varargin{i})
       case 'h'
           H = varargin{i+1};
       case 'e'
           E = varargin{i+1};
       case 'conn'
           conn = varargin{i+1};
       case 'sidedness'
           sidedness = lower(varargin{i+1});
       case 'tail'
           tail = lower(varargin{i+1});
       case 'parallel'
           use_parallel = varargin{i+1};
       case 'seed'
           seed = varargin{i+1};
       otherwise
           error('Unknown option: %s', varargin{i});
   end
end

design = lower(design);

% ============================================================
% Sanity checks
% ============================================================
assert(isa(fmri_dat_subj,'fmri_data_st'));
[nVox, nSubj] = size(fmri_dat_subj.dat);

if isempty(covariates)
   use_covariates = false;
else
   assert(size(covariates,1)==nSubj, ...
       'covariates must have nSubj rows');
   use_covariates = true;
end

grp_vals = [];

display_sign = 1;   % sign of the SIGNED outputs relative to the internal t; -1 for twosample (set below)
switch design
   case 'onesample'
       assert(isempty(group));
   case 'twosample'
       % The internal t is grp_vals(1) minus grp_vals(2) (lower code minus
       % higher code). The SIGNED outputs (tfce_dat, info.t_real) are flipped so
       % positive means the HIGHER group code has the higher value, as the slope
       % of a GLM on the group code (e.g. +1 IBS / -1 CFS: positive = IBS > CFS).
       display_sign = -1;
       assert(~isempty(group), ...
           'design ''twosample'' needs a grouping variable, but group is empty.');
       assert(numel(group)==nSubj, ...
           'group has %d elements but there are %d subjects.', numel(group), nSubj);
       grp_vals = unique(group(:));
       % A bare assert here reads as "Assertion failed" and says nothing, which on
       % 2026-10-02 cost 17 failed prep_3a runs and ~2.5 h before the cause was
       % found. The usual cause is NOT a malformed grouping variable: it is a
       % CONTINUOUS second-level predictor stored in DAT.BETWEENPERSON.group,
       % which several LaBGAS models do deliberately - the field is named "group"
       % for plumbing and plot labels while holding a continuous score. This
       % function implements 'onesample' and 'twosample' only; there is no
       % continuous-predictor TFCE design, so doTFCE must be false for those
       % models.
       assert(numel(grp_vals)==2, ...
           ['design ''twosample'' needs exactly 2 group levels, found %d ' ...
            '(values: %s).\nIf this is a CONTINUOUS predictor stored in ' ...
            'DAT.BETWEENPERSON.group - which several models do, naming it ' ...
            '"group" only for plumbing - use design ''regression'' instead.'], ...
           numel(grp_vals), mat2str(grp_vals(1:min(6,end))', 4));
       % WITH COVARIATES, 'twosample' IS RUN AS 'regression' (2026-12-16).
       % The two-sample t below is computed on the RAW maps, so with covariates
       % the observed TFCE map was the UNADJUSTED group difference, while the
       % Freedman-Lane null removed the covariates without the group in the
       % model. Inference was then on covariate-residualised data, which
       % attenuates the group effect when group and covariate are correlated,
       % and the map shown was not the adjusted effect. The correct statistic is
       % the OLS t of the group column in  Y ~ 1 + group + covariates, which is
       % exactly design 'regression' with a 0/1 predictor. Coded 1 for
       % grp_vals(1), so the sign matches the two-sample t (mean of grp_vals(1)
       % minus mean of grp_vals(2)). Without covariates 'twosample' is unchanged
       % (Welch t, label permutation).
       if use_covariates
           group = double(group(:) == grp_vals(1));
           design = 'regression';
           fprintf(['group_tfce_from_subject_maps: ''twosample'' with %d covariate(s) runs as ' ...
                    '''regression'' (OLS t of the group, coded 1 = %s, adjusted for the covariates; ' ...
                    'Freedman-Lane).\n'], size(covariates,2), num2str(grp_vals(1)));
       end
   case 'regression'
       assert(~isempty(group) && numel(group)==nSubj, ...
           'design ''regression'' needs a predictor with one value per subject (%d).', nSubj);
       group = double(group(:));
       assert(all(isfinite(group)), ...
           'the regression predictor contains NaN or Inf; drop those subjects upstream');
       % A BINARY predictor is allowed (since 2026-12-16): its slope is the
       % covariate-adjusted difference between the two groups, which is how a
       % group effect with covariates, or one group against a reference in a
       % three-group design, is tested.
       assert(numel(unique(group)) >= 2, ...
           'the regression predictor is constant; there is no slope to test.');
   otherwise
       error('Unknown design');
end

% ============================================================
% Step 1: Residualise subject maps (Freedman–Lane)
% ============================================================
Y = fmri_dat_subj.dat; % [nVox × nSubj]

if use_covariates
   % residualizeFold mean-centers the covariates and removes only the
   % covariate-attributable variation, leaving the intercept absorbed. That
   % is exactly what is needed here: for 'onesample' the intercept is the
   % effect of interest and must survive into R (see header). It also uses a
   % truncated SVD, so collinear or fold-constant covariates give a
   % minimum-norm solution instead of a backslash warning.
   assert(all(isfinite(covariates(:))), ...
       'covariates contain NaN or Inf; handle missing values upstream');
   [Rt, ~, nuis] = residualizeFold(Y', [], covariates, []);
   R = Rt';
   Y_hat = Y - R;                % fitted nuisance effect
   nuisance_rank = nuis.rank;
else
   R = Y;
   Y_hat = zeros(size(Y));
   nuisance_rank = 0;
end

% ============================================================
% Helper: group-level t-maps
% ============================================================
t_one = @(dat) one_sample_tmap(dat);
t_two = @(datA,datB) two_sample_tmap(datA,datB);

% For 'regression' the design is FIXED across permutations - only the
% residuals move - so its projection is computed once here.
reg_proj = [];
if strcmp(design,'regression')
   if use_covariates
       D = [ones(nSubj,1), group, covariates];
   else
       D = [ones(nSubj,1), group];
   end
   reg_proj = regression_projection(D, 2);
end

% ============================================================
% REAL t-map
% ============================================================
switch design
   case 'onesample'
       t_real = t_one(Y);

   case 'twosample'
       idxA = group==grp_vals(1);
       idxB = group==grp_vals(2);
       t_real = t_two(Y(:,idxA),Y(:,idxB));

   case 'regression'
       t_real = regression_tmap(Y, reg_proj);
end

% The observed map fixes the integration grid; every permutation then reuses
% it. Letting each map derive its own dh from its own maximum makes the null
% slightly incomparable to the observed statistic.
[tfce_real, tfce_dh] = tfce_one_fmri_dat( ...
   t_real,...
   fmri_dat_subj.removed_voxels,...
   fmri_dat_subj.volInfo,...
   H,E,conn,sidedness,tail,[]);

if isempty(tfce_dh) || all(tfce_real == 0)
   error('group_tfce_from_subject_maps:tfceEmpty', ...
       ['The observed statistic map has no positive values in the requested ' ...
        'tail, so TFCE is identically zero and there is nothing to test. ' ...
        'Check the ''sidedness'' and ''tail'' options.']);
end

TFCE_real_max = max(tfce_real);

% tfce_dat is the DISPLAY map and carries the direction of the effect: a
% two-sided TFCE is max(TFCE(+t), TFCE(-t)) >= 0, so the sign is taken from
% the observed statistic; a one-sided 'neg' test is stored as negative.
% Inference (TFCE_real, the null, p-values) stays unsigned. (2026-12-17)
% For 'twosample' the sign is flipped (display_sign, set above) so that
% positive = the higher group code has the higher value.
switch sidedness
    case 'two'
        tfce_signed = display_sign .* sign(reshape(double(t_real), size(tfce_real))) .* tfce_real;
    otherwise
        if strcmp(tail, 'neg'), tfce_signed = -display_sign .* tfce_real; else, tfce_signed = display_sign .* tfce_real; end
end
tfce_dat = fmri_dat_subj;
tfce_dat.dat = single(tfce_signed);
tfce_dat.dat_descrip = sprintf('TFCE (%s, FL), signed by the observed statistic',design);

% ============================================================
% PERMUTATIONS (Freedman–Lane)
% ============================================================
TFCE_perm = zeros(nVox,nPerm,'single');
TFCE_null_max = zeros(nPerm,1,'single');

track_progress = use_parallel && nPerm>1;
q = [];

if track_progress
   pool = gcp('nocreate');
   if isempty(pool), parpool; end
   tracker = ProgressTracker(nPerm);
   q = parallel.pool.DataQueue;
   afterEach(q,@(~) tracker.update());
end

% 'parallel',false now really runs serially. Previously the parfor executed
% regardless, and send(q,1) below referenced a q that had never been created,
% so the option errored instead of disabling parallelism.
if use_parallel
   maxWorkers = Inf;
else
   maxWorkers = 0;
end

% The permutation loop below is a parfor, and its rand/randperm calls run on
% workers, whose streams a client-side rng() never reaches - so seeding on the
% client does NOT make this reproducible. setParforStream installs a Threefry
% substream per iteration instead, so the draws depend only on
% (seed, stageOffset, iter): not on which worker ran an iteration, how many
% workers the pool has, or the order iterations complete in.
%
% Stage offset 5e6 continues the series used by the ENet/PLSDA/PLSR pipelines
% (1e6 outer CV, 2e6 permutation, 3e6 bootstrap, 4e6 learning curve), so TFCE
% never draws from the same substreams as those stages.
%
% A seed is always resolved and always returned in info.seed. Behaviour stays
% random by default - no silent determinism - but every run can be reproduced
% exactly afterwards by passing back the seed it reports.
if isempty(seed)
   seed = randi(2^31-1);
end
tfce_stage_offset = 5e6;

parfor (p = 1:nPerm, maxWorkers)

   setParforStream(seed, tfce_stage_offset, p);

   % --- permute residuals ---
   switch design
       case 'onesample'
           signs = (rand(nSubj,1)>0.5)*2-1;
           R_perm = R .* signs';

       case 'twosample'
           % Permute the residuals and hold the group labels FIXED. The
           % previous code permuted both by the same index, which preserves
           % the residual-to-label pairing and therefore changes nothing:
           % with no covariates every permuted statistic came out exactly
           % equal to the observed one (verified: 200/200 identical), so the
           % null was degenerate and the test had no power.
           R_perm = R(:,randperm(nSubj));
           gA = group == grp_vals(1);
           gB = group == grp_vals(2);

       case 'regression'
           % Freedman-Lane: permute the residuals of the reduced (nuisance-only)
           % model and hold the predictor fixed, as for 'twosample'. R keeps the
           % per-voxel mean, which is constant over subjects and so unaffected by
           % the permutation; the intercept in the full model absorbs it.
           R_perm = R(:,randperm(nSubj));
   end

   % --- reconstruct data ---
   Yp = Y_hat + R_perm;

   % --- compute permuted t-map ---
   switch design
       case 'onesample'
           t_perm = t_one(Yp);

       case 'twosample'
           t_perm = t_two(Yp(:,gA),Yp(:,gB));

       case 'regression'
           t_perm = regression_tmap(Yp, reg_proj);
   end

   tf = tfce_one_fmri_dat( ...
       t_perm,...
       fmri_dat_subj.removed_voxels,...
       fmri_dat_subj.volInfo,...
       H,E,conn,sidedness,tail,tfce_dh);

   TFCE_perm(:,p) = single(tf);
   TFCE_null_max(p) = max(tf);

   if track_progress
       send(q,1);
   end

end

% ============================================================
% P-values
% ============================================================
p_vox = (sum(TFCE_perm >= tfce_real,2)+1) ./ (nPerm+1);
p_global = (sum(TFCE_null_max >= TFCE_real_max)+1)/(nPerm+1);

% Voxelwise FWE from the max-statistic null. Factored into its own function so
% the same arithmetic can be applied retrospectively to results saved before FWE
% was implemented, which store TFCE_real and TFCE_null_max but no p_FWE.
p_fwe = tfce_fwe_from_null(tfce_real, TFCE_null_max);

p_img = statistic_image('type','p');
p_img.volInfo = fmri_dat_subj.volInfo;
p_img.removed_voxels = fmri_dat_subj.removed_voxels;
p_img.dat = p_vox;
p_img.p  = p_vox;
% NOTE: every voxel is flagged significant here on purpose. This object is a
% carrier for the p-values; thresholding is the caller's job, typically via
% thresholded_fmri_data_from_statistic_image. Do not read .sig as a result.
p_img.sig = logical(true(size(p_img.dat,1),1));

info.TFCE_real = tfce_real;                % unsigned (two-sided: max over both tails); inference uses this
info.t_real = single(display_sign .* t_real(:)); % observed t, same voxel order; sign = direction (twosample: positive = higher group code higher)
info.TFCE_null = TFCE_perm;
info.TFCE_real_max = TFCE_real_max;
info.TFCE_null_max = TFCE_null_max;
info.p_TFCE_global = p_global;
info.p_FWE = p_fwe;                        % voxelwise FWE, max-statistic null
info.design = design;                      % 'regression' when 'twosample' had covariates
info.nuisance_rank = nuisance_rank;
info.tfce_dh = tfce_dh;
info.seed = seed;                          % rerun with 'seed', info.seed to reproduce
info.rng_stage_offset = tfce_stage_offset;

end

% ============================================================
% Helper functions
% ============================================================
function tmap = one_sample_tmap(dat)
% dat: [nVox × nSubj]

n = size(dat,2);
m = mean(dat,2);
s = std(dat,0,2);

tmap = m ./ (s ./ sqrt(n));
end

function tmap = two_sample_tmap(datA, datB)
% datA: [nVox × nA], datB: [nVox × nB]

nA = size(datA,2);
nB = size(datB,2);

mA = mean(datA,2);
mB = mean(datB,2);

vA = var(datA,0,2);
vB = var(datB,0,2);

tmap = (mA - mB) ./ sqrt(vA./nA + vB./nB);
end

function P = regression_projection(D, col)
% Precomputes what regression_tmap needs for the OLS t of column col of the
% full-rank design D [nSubj × p].
[n, p] = size(D);
assert(rank(D) == p, ...
   'the regression design (intercept, predictor, covariates) is rank-deficient');
[Q, Rr] = qr(D, 0);
P.pinvD = Rr \ Q';                      % [p × n], B = pinvD * Y'
P.D = D;
P.col = col;
P.df = n - p;
Ri = inv(Rr);
P.c = Ri(col,:) * Ri(col,:)';           % [inv(D'D)](col,col)
end

function tmap = regression_tmap(dat, P)
% dat: [nVox × nSubj]; OLS t of the slope in column P.col of P.D.
B = P.pinvD * dat';                     % [p × nVox]
res = dat' - P.D * B;                   % [nSubj × nVox]
s2 = sum(res.^2, 1) ./ P.df;
tmap = (B(P.col,:) ./ sqrt(s2 .* P.c))';
end