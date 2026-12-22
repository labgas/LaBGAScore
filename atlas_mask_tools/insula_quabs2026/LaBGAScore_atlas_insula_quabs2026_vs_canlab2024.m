%% LaBGAScore_atlas_insula_quabs2026_vs_canlab2024.m
%
%
% *USAGE*
%
% Reproduces the tables in README.md ("How canlab2024 maps onto the four
% regions"): how the insula parcels of canlab2024_fine_2mm, at each label
% level, overlap the four regions of Quabs et al. (Nature 2026). Writes
% insula_quabs2026_vs_canlab2024.md into the outputs folder of
% LaBGAScore_atlas_insula_quabs2026.m, which must have run first.
%
% labels_2 is the finest level (Glasser parcels; identical to .labels in
% canlab2024), labels_3 the intermediate and labels_4 the coarsest; labels_5
% only names the source atlas.
%
%
% *DEPENDENCIES*
%
% CanlabCore, Neuroimaging_Pattern_Masks (canlab2024_fine_2mm), SPM12
%
%
% ..
%     2026-12-22  v1.0  Lukas Van Oudenhove, with Claude
%     Copyright (C) 2026 Lukas Van Oudenhove. GPLv3.
% ..

quabs_dir = fullfile(fileparts(mfilename('fullpath')), 'downloaded');
md_min_pct = 5;

atl = load_atlas('canlab2024_fine_2mm');
out = fullfile(quabs_dir, 'insula_quabs2026_vs_canlab2024.md');
parts = {};

for level = {'labels_4', 'labels_3', 'labels_2'}
    f = [tempname '.md'];
    LaBGAScore_insula_quabs2026_overlap(atl, 'level', level{1}, 'markdown', f, 'md_min_pct', md_min_pct, ...
        'quabs_dir', quabs_dir, 'noverbose');
    fid = fopen(f, 'r', 'n', 'UTF-8'); parts{end+1} = fread(fid, inf, '*char')'; fclose(fid); %#ok<SAGROW>
    delete(f);
end

fid = fopen(out, 'w', 'n', 'UTF-8');
fprintf(fid, '%s', strjoin(parts, newline));
fclose(fid);
fprintf('written: %s\n', out);
