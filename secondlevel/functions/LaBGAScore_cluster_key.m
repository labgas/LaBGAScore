function [names, key] = LaBGAScore_cluster_key(regs, varargin)
% LaBGAScore_cluster_key  Stable column names and a key table for extracted clusters.
%
%   [names, key] = LaBGAScore_cluster_key(regs)
%   [names, key] = LaBGAScore_cluster_key(regs, 'source_file', f, 'source_var', v, 'source', s)
%
%   regs   region array, in the order the values were extracted.
%
%   names  1 x k cellstr of table column names, r<index>_<label>, e.g.
%          'r064_superior_premotor_R'. <index> is the cluster's position in
%          regs. When regs are c2a's stored region objects, that position is
%          the region_index column of c2a's printed region tables, so a column
%          maps onto exactly one row of the html report, whatever order the
%          report sorts its rows in.
%   key    k x n table, one row per cluster: column, region_index, label,
%          n_voxels, volume_mm3, peak_x/y/z (mm, voxel with the largest
%          |statistic|), center_x/y/z (mm), peak_stat (signed), stat, sign,
%          plus the source fields passed in.
%
%   Why: extraction scripts used to name columns by atlas label alone and
%   number repeats in region order ('M1_R_4'), while c2a's tables sort rows
%   alphabetically. Nothing in the CSV pointed to a row of the report, and
%   labels drift when the atlas is updated (3 of 116 MoodBugs WP2 TFCE
%   clusters changed label between September and December 2026).
%
%   Options (copied into every row of key; default ''):
%     'source_file'  results file the regions were read from
%     'source_var'   variable name in that file
%     'source'       free text, e.g. 'c2a stored' or 'rebuilt from TFCE image'
%
% See also: LaBGAScore_c2a_region_file, region/extract_data

p = inputParser;
p.addParameter('source_file', '', @(x) ischar(x) || isstring(x));
p.addParameter('source_var',  '', @(x) ischar(x) || isstring(x));
p.addParameter('source',      '', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});
o = p.Results;

k   = numel(regs);
wid = max(3, numel(num2str(k)));

label = cell(k,1);
for i = 1:k
    s = regs(i).shorttitle;
    if isempty(s), s = 'unlabeled'; end
    label{i} = char(s);
end

names = cell(1,k);
for i = 1:k
    names{i} = sprintf('r%0*d_%s', wid, i, matlab.lang.makeValidName(label{i}));
end

n_vox = zeros(k,1); vol = nan(k,1);
peak = nan(k,3); ctr = nan(k,3); pstat = nan(k,1);
stat = cell(k,1); sgn = cell(k,1);
for i = 1:k
    r = regs(i);
    n_vox(i) = size(r.XYZ, 2);
    if ~isempty(r.voxSize), vol(i) = n_vox(i) * prod(abs(r.voxSize(:)')); end
    if ~isempty(r.mm_center), ctr(i,:) = r.mm_center(:)'; end
    z = double(r.Z(:));
    if ~isempty(z) && size(r.XYZmm, 2) == numel(z)
        [~, j] = max(abs(z));
        peak(i,:) = r.XYZmm(:, j)';
        pstat(i)  = z(j);
    end
    stat{i} = char(r.Z_descrip);
    if isnan(pstat(i)), sgn{i} = '';
    elseif pstat(i) >= 0, sgn{i} = 'positive';
    else, sgn{i} = 'negative';
    end
end

key = table(names(:), (1:k)', label, n_vox, vol, ...
            peak(:,1), peak(:,2), peak(:,3), ctr(:,1), ctr(:,2), ctr(:,3), ...
            pstat, stat, sgn, ...
            repmat({char(o.source)}, k, 1), repmat({char(o.source_file)}, k, 1), ...
            repmat({char(o.source_var)}, k, 1), ...
            'VariableNames', {'column','region_index','label','n_voxels','volume_mm3', ...
                              'peak_x','peak_y','peak_z','center_x','center_y','center_z', ...
                              'peak_stat','stat','sign','source','source_file','source_var'});

end
