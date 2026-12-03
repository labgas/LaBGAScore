function [f, how] = LaBGAScore_c2a_region_file(results_file)
% LaBGAScore_c2a_region_file  Locate the file holding c2a's region objects.
%
%   [f, how] = LaBGAScore_c2a_region_file(results_file)
%
%   results_file is prep_3a's results file, e.g.
%   .../results/regression_stats_and_maps_contrasts_no_scaling_vox_gm.mat or
%   .../results/parcelwise_stats_and_maps_contrasts_no_scaling_parc_gm.mat.
%
%   Since c2a v8.6 (2026-12-03), c2a saves its region objects, region tables
%   and TFCE thresholded images to a file of their own,
%   c2a_regions_<results file name>, next to the results file. Before that
%   it appended them INTO prep_3a's results file, where every later prep_3a
%   run deleted them: prep_3a saves that file without -append. On 2-3
%   October 2026 that removed them from 7 models in 3 studies.
%
%   f    the file to load region objects from:
%          - c2a_regions_<name> if it exists                  (how = 'c2a file')
%          - else results_file, if it still holds region_objs_* (how = 'legacy')
%          - else c2a_regions_<name>, which does not exist     (how = 'missing')
%   how  'c2a file' | 'legacy' | 'missing'
%
%   Callers should error, or rebuild, when how is 'missing'.
%
% See also: c2a_second_level_regression, LaBGAScore_cluster_key

[d, n, e] = fileparts(results_file);
c2a_file  = fullfile(d, ['c2a_regions_' n e]);

if isfile(c2a_file)
    f = c2a_file; how = 'c2a file';
    return
end

if isfile(results_file)
    w = whos('-file', results_file);
    if any(startsWith({w.name}, 'region_objs_'))
        f = results_file; how = 'legacy';
        fprintf(['Reading region objects from prep_3a''s results file (written by c2a ' ...
                 'before v8.6). A prep_3a rerun deletes them there; rerun c2a to move ' ...
                 'them to %s.\n'], c2a_file);
        return
    end
end

f = c2a_file; how = 'missing';

end
