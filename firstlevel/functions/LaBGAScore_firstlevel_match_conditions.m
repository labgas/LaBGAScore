function match = LaBGAScore_firstlevel_match_conditions(trial_type, conditions, label)
% LaBGAScore_firstlevel_match_conditions  Map events.tsv trial types onto DSGN conditions.
%
% match = LaBGAScore_firstlevel_match_conditions(trial_type, conditions)
% match = LaBGAScore_firstlevel_match_conditions(trial_type, conditions, label)
%
% Returns a T x C logical matrix: match(t,c) is true when condition name
% conditions{c} CONTAINS trial type trial_type(t). This is the rule the
% first-level scripts have always used to fill onsets. It is deliberately
% not an exact match: it lets one condition collect several trial types by
% naming them all, e.g. a condition 'infl_2_infl_3_infl_4' collects trials of
% type infl_2, infl_3 and infl_4.
%
% The price of that rule is that a trial type which is a substring of more
% than one condition name (e.g. 'cue_C1' in both 'cue_C1' and 'cue_C10') is
% modelled in all of them, twice-counted without any message. This function
% errors in that case. Undefined (empty) trial types never match.
%
% INPUTS
%   trial_type   categorical, string or cellstr vector (events.tsv trial_type)
%   conditions   1 x C cellstr, DSGN.conditions for this run
%   label        optional char used in the error message (e.g. 'sub-01 run-1')
%
% Used by LaBGAScore_firstlevel_s2_fit_model.m,
% LaBGAScore_firstlevel_s2a_fit_model_multisess_multitask.m and
% LaBGAScore_firstlevel_pmods.m
%
% -------------------------------------------------------------------------
% Lukas Van Oudenhove, 2026/12/23                                      v1.0
% -------------------------------------------------------------------------

if nargin < 3, label = ''; end

if iscategorical(trial_type)
    tt = cellstr(trial_type);
    tt(isundefined(trial_type)) = {''};
else
    tt = cellstr(trial_type);
end
tt = tt(:);
conditions = cellstr(conditions);

match = false(numel(tt), numel(conditions));
for c = 1:numel(conditions)
    for t = 1:numel(tt)
        match(t,c) = ~isempty(tt{t}) && contains(conditions{c}, tt{t});
    end
end

multi = find(sum(match,2) > 1);
if ~isempty(multi)
    types = unique(tt(multi));
    msg = cell(numel(types),1);
    for i = 1:numel(types)
        row = find(strcmp(tt, types{i}), 1);
        msg{i} = sprintf('  trial type "%s" -> %s', types{i}, strjoin(conditions(match(row,:)), ', '));
    end
    error('LaBGAScore:firstlevel:multimatch', ...
        ['%s: %d trial(s) match more than one condition in DSGN.conditions, so they would be modelled ' ...
         'in each of them:\n%s\nA condition collects every trial type its name contains; rename the ' ...
         'conditions (or the trial types in events.tsv) so that each trial type falls in one condition.'], ...
        label, numel(multi), strjoin(msg, newline));
end

end
