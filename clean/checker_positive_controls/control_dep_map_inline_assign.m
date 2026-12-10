function out = control_dep_map_inline_assign(k)
% CONTROL_DEP_MAP_INLINE_ASSIGN  positive control for LaBGAScore_dep_map's
% variable detection. Not part of any pipeline.
%
% vol is a LOCAL VARIABLE here, but it is only ever assigned as the second
% statement on a line (after ';' and after ','). MarsBaR, inside SPM12,
% defines @maroi_image/vol, so a detector that only reads the name at the
% start of each line reports a false spm12 edge for vol - exactly what
% happened to LaBGAScore_cluster_key on 2026-12-10.
%
% Checked by run_dep_map_control.m: the dep_map of this file must contain
% NO edge for vol.

n_vox = zeros(k,1); vol = nan(k,1);
for i = 1:k
    if n_vox(i) >= 0, vol(i) = n_vox(i) * 2; end
end
out = vol;

end
