%% run_dep_map_control.m
%
% Verifies that LaBGAScore_dep_map does not report a local variable as a
% call when it is assigned only after ';' or ',' on a line. Run from MATLAB
% with LaBGAScore on the path; uses the cached dependency index.
%
% PASS: no edge for vol in control_dep_map_inline_assign.m.
% FAIL (before dep_map v1.1): vol -> spm12 (MarsBaR @maroi_image/vol).
% -------------------------------------------------------------------------

ctl = fullfile(fileparts(mfilename('fullpath')), 'control_dep_map_inline_assign.m');
D = LaBGAScore_dep_map(ctl, 'maxdepth', 1, 'print', false);
if istable(D), E = D; else, E = D.edges; end
hit = E(strcmp(string(E.Callee), "vol"), :);
if isempty(hit)
    fprintf('DEP_MAP CONTROL OK - vol not reported as a call.\n');
else
    fprintf('!! DEP_MAP CONTROL FAIL - vol reported as a call into %s\n', strjoin(unique(string(hit.Repo)), ', '));
end
