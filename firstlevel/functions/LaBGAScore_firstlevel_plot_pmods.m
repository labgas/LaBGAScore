function f = LaBGAScore_firstlevel_plot_pmods(ons_durs, conditions, info, tr, nscans, hrf, titlestr, outfile)
% LaBGAScore_firstlevel_plot_pmods  Plot the modulated part of a first-level design.
%
% f = LaBGAScore_firstlevel_plot_pmods(ons_durs, conditions, info, tr, nscans, hrf, titlestr, outfile)
%
% Plots, for the conditions that carry parametric modulators, the
% unmodulated regressors (solid) and the modulated regressors (dashed) as
% predicted time courses, and both as design-matrix images. The modulated
% regressors use info.entered from LaBGAScore_firstlevel_pmods, i.e. the
% modulator values as SPM will use them after its own centring and
% orthogonalisation, and are labelled with SPM's regressor names.
%
% INPUTS
%   ons_durs    1 x C cell of [onsets durations] per condition (as in s2/s2a)
%   conditions  1 x C cellstr, DSGN.conditions for this run
%   info        second output of LaBGAScore_firstlevel_pmods
%   tr          DSGN.tr
%   nscans      number of volumes in the run
%   hrf         basis set as passed to onsets2fmridesign in s2/s2a
%   titlestr    figure title, e.g. 'sub-01 run-1'
%   outfile     .png to print to ('' = do not print)
%
% Replaces the plotting code that s2 and s2a carried for each pmod_type.
%
% -------------------------------------------------------------------------
% Lukas Van Oudenhove, 2026/12/23                                      v1.1
% -------------------------------------------------------------------------
% v1.1 2026/12/23: no y-axis label on the top panel: the regressor names
%   as tick labels pushed it off the figure (eBPT model_3 pilot)

K = numel(info.entered);
keep = cellfun(@(x) ~isempty(x), ons_durs(1:K)) & cellfun(@(e) size(e,1) > 0, info.entered);
ks = find(keep);
if isempty(ks), f = []; return; end

X_unmod = onsets2fmridesign(ons_durs(ks), tr, nscans .* tr, hrf);
X_unmod = X_unmod(:, 1:numel(ks));

X_mod = [];
modnames = {};
for k = ks
    for j = 1:size(info.entered{k},2)
        xm = onsets2fmridesign(ons_durs(k), tr, nscans .* tr, hrf, ...
            'parametric_singleregressor', {info.entered{k}(:,j)});
        X_mod = [X_mod, xm(:,1)]; %#ok<AGROW>
        modnames{end+1} = info.colnames{k}{j}; %#ok<AGROW>
    end
end

z = @(X) (X - mean(X,1)) ./ max(std(X,0,1), eps);

f = figure;
colors = get(f, 'DefaultAxesColorOrder');

% top panel: every regressor of the modulated conditions on its own row, in
% SPM's order (condition, then its modulators); unmodulated solid, modulated
% dashed, one colour per condition
X_all = []; rownames = {}; rowcol = {}; ismod = [];
col = 0;
for i = 1:numel(ks)
    k = ks(i);
    X_all = [X_all, X_unmod(:,i)]; %#ok<AGROW>
    rownames{end+1} = conditions{k}; %#ok<AGROW>
    rowcol{end+1} = colors(mod(i-1,size(colors,1))+1,:); %#ok<AGROW>
    ismod(end+1) = false; %#ok<AGROW>
    for j = 1:size(info.entered{k},2)
        col = col + 1;
        X_all = [X_all, X_mod(:,col)]; %#ok<AGROW>
        rownames{end+1} = info.colnames{k}{j}; %#ok<AGROW>
        rowcol{end+1} = rowcol{end}; %#ok<AGROW>
        ismod(end+1) = true; %#ok<AGROW>
    end
end

subplot(2,2,[1 2]);
lh = plot_matrix_cols(z(X_all),'horizontal',[],rowcol',2,[0 nscans]);
for i = 1:numel(lh)
    if ismod(i), lh(i).LineStyle = '--'; lh(i).LineWidth = 1.5; end
end
ax1 = gca;
ax1.TickLabelInterpreter = 'none';
ax1.YTick = 1:numel(rownames);
ax1.YTickLabel = rownames;
ax1.XLabel.String = ['#volume (TR = ',num2str(tr),' sec)'];
ax1.XLim = [0 (nscans + 2)];
ax1.Title.String = 'Predicted activity (solid: unmodulated, dashed: modulated)';
local_style(ax1);

subplot(2,2,3);
imagesc(z(X_unmod)); colorbar
ax2 = gca;
ax2.TickLabelInterpreter = 'none';
ax2.XTick = 1:numel(ks);
ax2.XTickLabel = conditions(ks);
ax2.XTickLabelRotation = 45;
ax2.YLabel.String = ['#volume (TR = ',num2str(tr),' sec)'];
ax2.Title.String = 'Design matrix unmodulated';
local_style(ax2);

subplot(2,2,4);
imagesc(z(X_mod)); colorbar
ax3 = gca;
ax3.TickLabelInterpreter = 'none';
ax3.XTick = 1:numel(modnames);
ax3.XTickLabel = modnames;
ax3.XTickLabelRotation = 45;
ax3.YLabel.String = ['#volume (TR = ',num2str(tr),' sec)'];
ax3.Title.String = 'Design matrix modulated (as SPM enters them)';
local_style(ax3);

sgtitle(titlestr,'Color','red','FontSize',18,'FontWeight','bold','Interpreter','none');

% size explicitly: 'maximized' is a no-op headless (see s2/s2a)
plugin_set_figure_size('fig', f);

if ~isempty(outfile)
    print(f, outfile, '-dpng', '-r300');
end

end


function local_style(ax)
ax.FontSize = 11;
ax.XLabel.FontSize = 12; ax.XLabel.FontWeight = 'bold';
ax.YLabel.FontSize = 12; ax.YLabel.FontWeight = 'bold';
ax.Title.FontSize = 14; ax.Title.FontWeight = 'bold';
ax.TitleHorizontalAlignment = 'left';
end
