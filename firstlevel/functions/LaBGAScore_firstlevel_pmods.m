function [pmod, info] = LaBGAScore_firstlevel_pmods(O, conditions, pmodnames, opts, varargin)
% LaBGAScore_firstlevel_pmods  Parametric modulators of one run, as they will enter SPM.
%
% [pmod, info] = LaBGAScore_firstlevel_pmods(O, conditions, pmodnames, opts)
% [pmod, info] = LaBGAScore_firstlevel_pmods(..., 'subject', s, 'run', r, 'summaryfile', f)
%
% Builds the pmod field that the first-level scripts save into each
% condition's .mat file, which canlab_glm_subject_levels_old passes on to
% SPM. Shared by LaBGAScore_firstlevel_s2_fit_model.m and both branches of
% LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m, which used to
% carry three diverging copies of this code.
%
% WHAT SPM DOES WITH THE VALUES (spm_get_ons, SPM12)
%   For each condition SPM builds [ones, P1.^1..P1.^poly, P2.^1.., ...] and,
%   unless orthogonalisation is switched off (DSGN.orth_off = true, which sets
%   cond.orth = 0), passes it through spm_orth: serial Gram-Schmidt from left
%   to right. With one modulator that simply mean-centres it per condition.
%   With several, each is orthogonalised on the ones before it, so the LAST
%   modulator keeps only its unique variance and the earlier ones absorb the
%   shared variance. With orthogonalisation off nothing is centred: this
%   function then centres every modulator per condition itself.
%
% INPUTS
%   O          events table of the run, AFTER omission of spike trials
%   conditions DSGN.conditions for this run, 1 x C cellstr
%   pmodnames  DSGN.pmods for this run: 1 x K cell, K <= C, one cell per
%              condition, matched to the FIRST K conditions by position. Each
%              cell is a char (one modulator) or a cellstr (several, in the
%              order of opts.pmod_name). SPM names the modulated regressors
%              '<condition> x<name>^<order>*bf(1)': canlab_glm_subject_levels_old
%              appends a space to every condition name, so the unmodulated
%              regressor is '<condition> *bf(1)'. Contrast patterns can use
%              that space: '^<cond> \*' (unmodulated) vs '<cond> x<name>' (modulated)
%   opts       LaBGAS_options.pmods, with fields
%                pmod_name      char or cellstr: events.tsv column(s), one per modulator
%                pmod_polynom   polynomial order (default 1)
%                pmod_ortho_off true: no serial orthogonalisation; values are
%                               centred per condition here and DSGN.orth_off
%                               must be set (s2/s2a do this)
%                pmod_type      'parametric_standard' (the only one SPM fits)
%                pmod_scaling   'raw' (default), 'zscore_cond' (z within
%                               condition) or 'zscore_run' (z across all
%                               trials of the modulated conditions in the run)
%
% OPTIONAL NAME-VALUE PAIRS
%   'subject'      char, for messages and the summary (default '')
%   'run'          char, for messages and the summary (default '')
%   'summaryfile'  path of a .tsv collecting one row per subject x run x
%                  condition x modulator; rows of this subject and run are
%                  replaced, so re-running a subject does not duplicate them
%
% OUTPUTS
%   pmod   1 x K cell; pmod{k} is a struct with fields name, param, poly,
%          each a 1 x M cell, ready to be stored as cond_struct{k}.pmod
%   info   struct with fields
%     orth       1 (SPM orthogonalises) or 0 (pmod_ortho_off)
%     match      T x C logical trial-to-condition matches
%     entered    1 x K cell, n_k x (M*poly) values as SPM will use them,
%                i.e. after its own orthogonalisation; for plotting/checking
%     colnames   1 x K cell of the corresponding SPM regressor names,
%                without the 'Sn(s) ' prefix and '*bf(1)' suffix
%     summary    table: subject, run, condition, modulator, column, n,
%                mean, sd, n_unique, scaling
%
% ERRORS (rather than a silently broken model)
%   - an events column named in pmod_name is missing
%   - a modulator value is NaN in a modulated condition: SPM would turn the
%     whole condition, its unmodulated regressor included, into NaN
%   - pmod_ortho_off with pmod_polynom > 1: SPM raises the values to powers
%     after this function centres them, so the higher-order terms would be
%     neither centred nor orthogonal to the main effect
%   - pmod_type 'parametric_singleregressor': not implemented in the fit
%   - a trial type matching more than one condition
%     (see LaBGAScore_firstlevel_match_conditions)
%
% WARNINGS
%   - a modulator name that contains a condition name (contrast-pattern clash)
%   - a modulator without variance in a condition: its regressor becomes all
%     zeros and contrasts on it are not estimable for this run
%   - modulators of one condition that are collinear
%
% -------------------------------------------------------------------------
% Lukas Van Oudenhove, 2026/12/23                                      v1.0
% -------------------------------------------------------------------------

% ---- options -------------------------------------------------------------
p = inputParser;
addParameter(p, 'subject', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'run', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'summaryfile', '', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
subj = char(p.Results.subject);
runlabel = char(p.Results.run);
label = strtrim([subj ' ' runlabel]);
if isempty(label), label = 'LaBGAScore_firstlevel_pmods'; end

if ~isfield(opts,'pmod_name') || isempty(opts.pmod_name)
    error('LaBGAScore:pmods:noname','%s: LaBGAS_options.pmods.pmod_name is not set', label);
end
cols = cellstr(opts.pmod_name);
M = numel(cols);

poly = 1;
if isfield(opts,'pmod_polynom') && ~isempty(opts.pmod_polynom), poly = opts.pmod_polynom; end
if ~(isscalar(poly) && poly >= 1 && poly == round(poly))
    error('LaBGAScore:pmods:poly','%s: pmod_polynom must be a positive integer', label);
end

ortho_off = isfield(opts,'pmod_ortho_off') && logical(opts.pmod_ortho_off);
if ortho_off && poly > 1
    error('LaBGAScore:pmods:orthpoly', ...
        ['%s: pmod_ortho_off = true cannot be combined with pmod_polynom > 1: SPM raises the values ' ...
         'to powers after they are centred here, so the higher-order terms would be neither centred ' ...
         'nor orthogonal to the main effect. Keep orthogonalisation on, or enter the polynomial terms ' ...
         'as separate, pre-centred modulators.'], label);
end

ptype = 'parametric_standard';
if isfield(opts,'pmod_type') && ~isempty(opts.pmod_type), ptype = opts.pmod_type; end
switch ptype
    case 'parametric_standard'
    case 'parametric_singleregressor'
        error('LaBGAScore:pmods:singleregressor', ...
            ['%s: pmod_type = ''parametric_singleregressor'' is not implemented in the fit: SPM always ' ...
             'models an unmodulated regressor next to the modulated one(s). Use ''parametric_standard''.'], label);
    otherwise
        error('LaBGAScore:pmods:type','%s: invalid pmod_type ''%s''', label, ptype);
end

scaling = 'raw';
if isfield(opts,'pmod_scaling') && ~isempty(opts.pmod_scaling), scaling = opts.pmod_scaling; end
if ~ismember(scaling, {'raw','zscore_cond','zscore_run'})
    error('LaBGAScore:pmods:scaling', ...
        '%s: invalid pmod_scaling ''%s'' (raw, zscore_cond or zscore_run)', label, scaling);
end

conditions = cellstr(conditions);
K = numel(pmodnames);
if K > numel(conditions)
    error('LaBGAScore:pmods:count', ...
        '%s: DSGN.pmods has %d cells but DSGN.conditions only %d; DSGN.pmods{run}{k} belongs to DSGN.conditions{run}{k}', ...
        label, K, numel(conditions));
end
names = cell(1,K);
for k = 1:K
    names{k} = cellstr(pmodnames{k});
    if numel(names{k}) ~= M
        error('LaBGAScore:pmods:count', ...
            ['%s: condition %s has %d modulator name(s) in DSGN.pmods but pmod_name lists %d events ' ...
             'column(s); give one name per column, in the same order'], label, conditions{k}, numel(names{k}), M);
    end
end

% modulator names that contain a condition name make contrast patterns such as
% '.*rating.*' pick up modulated regressors of other conditions
allnames = unique([names{:}]);
for i = 1:numel(allnames)
    hit = conditions(cellfun(@(c) contains(allnames{i}, c), conditions));
    if ~isempty(hit)
        warning('LaBGAScore:pmods:nameclash', ...
            ['%s: modulator name ''%s'' contains condition name(s) %s: a contrast pattern for that ' ...
             'condition such as ''.*%s.*'' would also select the modulated regressors; rename the ' ...
             'modulator or anchor the pattern'], label, allnames{i}, strjoin(hit, ', '), hit{1});
    end
end

% ---- values --------------------------------------------------------------
vals = zeros(height(O), M);
for m = 1:M
    if ~ismember(cols{m}, O.Properties.VariableNames)
        error('LaBGAScore:pmods:column', ...
            '%s: events.tsv has no column ''%s'' (LaBGAS_options.pmods.pmod_name); columns are: %s', ...
            label, cols{m}, strjoin(O.Properties.VariableNames, ', '));
    end
    v = O.(cols{m});
    if iscell(v) || isstring(v)
        v = str2double(v); % 'n/a' and other text become NaN, caught below
    elseif ~isnumeric(v) && ~islogical(v)
        error('LaBGAScore:pmods:column','%s: events column ''%s'' is not numeric', label, cols{m});
    end
    vals(:,m) = double(v(:));
end

match = LaBGAScore_firstlevel_match_conditions(O.trial_type, conditions, label);
inpmod = any(match(:,1:K), 2);

for k = 1:K
    idx = match(:,k);
    for m = 1:M
        nn = sum(isnan(vals(idx,m)));
        if nn > 0
            error('LaBGAScore:pmods:nan', ...
                ['%s: %d of %d trials of condition %s have no value for modulator %s (events column ''%s''). ' ...
                 'SPM would turn the whole condition, its unmodulated regressor included, into NaN. ' ...
                 'Fill these values (e.g. with the condition mean) or give the trials a trial_type of ' ...
                 'their own in events.tsv before fitting.'], label, nn, sum(idx), conditions{k}, names{k}{m}, cols{m});
        end
    end
end

% ---- scaling and centring ------------------------------------------------
scaled = vals;
switch scaling
    case 'zscore_run'
        for m = 1:M
            ref = vals(inpmod,m);
            s = std(ref);
            if s > 0
                scaled(inpmod,m) = (ref - mean(ref)) ./ s;
            else
                scaled(inpmod,m) = 0;
            end
        end
    case 'zscore_cond'
        for k = 1:K
            idx = match(:,k);
            for m = 1:M
                ref = vals(idx,m);
                s = std(ref);
                if sum(idx) > 1 && s > 0
                    scaled(idx,m) = (ref - mean(ref)) ./ s;
                else
                    scaled(idx,m) = 0;
                end
            end
        end
end

pmod = cell(1,K);
entered = cell(1,K);
colnames = cell(1,K);
rows = {};
for k = 1:K
    idx = match(:,k);
    n = sum(idx);
    P = scaled(idx,:);
    if ortho_off && n > 0
        P = P - mean(P,1); % SPM does not centre when orth = 0
    end
    pmod{k} = struct('name', {names{k}}, ...
                     'param', {arrayfun(@(m) P(:,m), 1:M, 'UniformOutput', false)}, ...
                     'poly', {repmat({poly}, 1, M)});

    % design columns as SPM's spm_get_ons will build them
    U = ones(n,1);
    cn = {};
    for m = 1:M
        for j = 1:poly
            U = [U, P(:,m).^j]; %#ok<AGROW>
            cn{end+1} = sprintf('%s x%s^%d', conditions{k}, names{k}{m}, j); %#ok<AGROW> % as in SPM.xX.name
        end
    end
    if ~ortho_off && n > 0
        U = local_orth(U);
    end
    entered{k} = U(:,2:end);
    colnames{k} = cn;

    for m = 1:M
        raw = vals(idx,m);
        sd = std(raw);
        if n == 0, sd = NaN; end
        rows(end+1,:) = {subj, runlabel, conditions{k}, names{k}{m}, cols{m}, n, ...
                         mean(raw), sd, numel(unique(raw)), scaling}; %#ok<AGROW>
        if n > 0 && numel(unique(raw)) < 2
            warning('LaBGAScore:pmods:novariance', ...
                ['%s: modulator %s has the same value (%g) on all %d trials of condition %s. Its regressor ' ...
                 'becomes all zeros, so contrasts on it are not estimable for this run: leave this subject ' ...
                 'out of second-level analyses of this modulator.'], label, names{k}{m}, raw(1), n, conditions{k});
        end
    end
    if M > 1 && n > M && rank([ones(n,1) P]) < M + 1
        warning('LaBGAScore:pmods:collinear', ...
            '%s: the %d modulators of condition %s are collinear in this run', label, M, conditions{k});
    end
end

summary = cell2table(rows, 'VariableNames', ...
    {'subject','run','condition','modulator','column','n','mean','sd','n_unique','scaling'});

info = struct('orth', double(~ortho_off), 'match', match, 'entered', {entered}, ...
              'colnames', {colnames}, 'summary', summary);

% ---- model-level summary file ---------------------------------------------
sf = char(p.Results.summaryfile);
if ~isempty(sf) && ~isempty(summary)
    if isfile(sf)
        old = readtable(sf, 'FileType','text', 'Delimiter','\t', 'TextType','char');
        if ~isempty(old)
            old.subject = cellstr(string(old.subject));
            old.run = cellstr(string(old.run));
            keep = ~(strcmp(old.subject, subj) & strcmp(old.run, runlabel));
            old = old(keep, :);
            for v = {'condition','modulator','column','scaling'}
                old.(v{1}) = cellstr(string(old.(v{1})));
            end
            summary = [old; summary];
        end
    end
    writetable(summary, sf, 'FileType','text', 'Delimiter','\t');
end

end


function U = local_orth(U)
% serial orthogonalisation as SPM's spm_orth (default 'pad' mode: a column
% that is fully explained by the ones before it becomes zeros)
if exist('spm_orth','file') == 2
    U = spm_orth(U);
    return
end
for i = 2:size(U,2)
    X = U(:,1:i-1);
    U(:,i) = U(:,i) - X * (pinv(X) * U(:,i));
    if norm(U(:,i)) < 1e-10 * max(1, norm(X(:))), U(:,i) = 0; end
end
end
