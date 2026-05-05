function [ax1, ax2] = plot_anatomical_mapping(bt, ci, avAct, ciAct, vmax_act)
% PLOT_ANATOMICAL_MAPPING  Publication-ready panels for anatomical mapping.
%
% Syntax:
%   [ax1, ax2] = plot_anatomical_mapping(bt, ci, avAct, ciAct)
%   [ax1, ax2] = plot_anatomical_mapping(bt, ci, avAct, ciAct, vmax_act)
%
% Inputs:
%   bt       - Backprojected tract coefficients (10 x 1), from backproject_glme_cond
%   ci       - 95% CI for coefficients (10 x 2), [lower upper]
%   avAct    - Mean activation per segment (1 x 10 or 10 x 1), from getActAtAmplitude
%   ciAct    - 95% CI for activation (10 x 2), [lower upper]
%   vmax_act - (optional) Upper limit for activation y-axis, default: auto
%
% Outputs:
%   ax1 - Axes handle for coefficient panel
%   ax2 - Axes handle for activation panel
%
% Example:
%   [bt, ~, ci] = backproject_glme_cond(glme, pcainfo.coeff, cond);
%   [avAct, ciAct] = getActAtAmplitude(wPAM, data, cond, kamp);
%   plot_anatomical_mapping(bt, ci, avAct, ciAct);

if nargin < 5, vmax_act = []; end

avAct = avAct(:);
bt    = bt(:);

nSeg = 10;
x    = 1:nSeg;

% ---- Color definitions ----
bg = [1 1 1];

% Panel a colours are handled inside plot_coef_panel.  Panel b still builds
% its gray→blue bar colours locally.
cmap_act   = cmap_act_gray_blue(256, bg, 0);
act_colors = val2color(avAct, cmap_act, [0 max(avAct)*1.05]);

% ---- Shared style ----
axFontSize   = 11;
labelFontSize = 13;
lineCol      = [0.3 0.3 0.3];

% ---- Figure ----
fig = figure('Color', bg, 'Position', [100 100 700 500], ...
    'Name', 'Anatomical mapping');

% ==================================================================
% Panel 1: Backprojected coefficients (delegated to plot_coef_panel)
% ==================================================================
ax1 = subplot(2,1,1, 'Parent', fig);
plot_coef_panel(ax1, bt, ci, 'ShowXLabels', false);
ylabel(ax1, 'Coefficient (logit)', 'FontSize', labelFontSize);
title(ax1, 'Backprojected model coefficients', 'FontSize', labelFontSize, 'FontWeight', 'bold');
set(ax1, 'FontSize', axFontSize, 'Color', bg);

% ==================================================================
% Panel 2: Mean activation at threshold
% ==================================================================
ax2 = subplot(2,1,2, 'Parent', fig);
hold(ax2, 'on');

% CI shading
ci_act_lower = ciAct(:,1);
ci_act_upper = ciAct(:,2);
fill(ax2, [x, fliplr(x)], [ci_act_lower', fliplr(ci_act_upper')], ...
    [0.60 0.70 0.78], 'FaceAlpha', 0.20, 'EdgeColor', 'none');

% Bars
for i = 1:nSeg
    bar(ax2, x(i), avAct(i), 0.65, ...
        'FaceColor', act_colors(i,:), ...
        'EdgeColor', act_colors(i,:) * 0.85, ...
        'LineWidth', 0.8);
end

% Error bars
for i = 1:nSeg
    plot(ax2, [x(i) x(i)], [ci_act_lower(i) ci_act_upper(i)], ...
        '-', 'Color', lineCol, 'LineWidth', 1.2);
    plot(ax2, [x(i)-0.12 x(i)+0.12], [ci_act_upper(i) ci_act_upper(i)], ...
        '-', 'Color', lineCol, 'LineWidth', 1.2);
    plot(ax2, [x(i)-0.12 x(i)+0.12], [ci_act_lower(i) ci_act_lower(i)], ...
        '-', 'Color', lineCol, 'LineWidth', 1.2);
end

ylabel(ax2, 'Fiber activation (%)', 'FontSize', labelFontSize);
xlabel(ax2, 'PLIC segment (anteromedial \rightarrow posterolateral)', 'FontSize', labelFontSize);
title(ax2, 'Mean activation at motor threshold', 'FontSize', labelFontSize, 'FontWeight', 'bold');

if ~isempty(vmax_act)
    ylim(ax2, [0 vmax_act]);
end

format_axis(ax2, nSeg, axFontSize, bg, true);

% Link x-axes
linkaxes([ax1 ax2], 'x');

end


% ==================================================================
% Helper: map values to colormap colors
% ==================================================================
function colors = val2color(vals, cmap, clim)
    vals = vals(:);
    n = size(cmap, 1);
    t = (vals - clim(1)) / (clim(2) - clim(1));
    t = max(0, min(1, t));
    idx = round(1 + t * (n - 1));
    idx = max(1, min(n, idx));
    colors = cmap(idx, :);
end


% ==================================================================
% Helper: consistent axis formatting
% ==================================================================
function format_axis(ax, nSeg, fontSize, bg, showXlabels)
    set(ax, ...
        'Color', bg, ...
        'FontSize', fontSize, ...
        'Box', 'off', ...
        'TickDir', 'out', ...
        'TickLength', [0.015 0.015], ...
        'XLim', [0.3 nSeg + 0.7], ...
        'XTick', 1:nSeg, ...
        'LineWidth', 0.8);

    if showXlabels
        xlabels = arrayfun(@(i) sprintf('%s', upper(roman(i))), 1:nSeg, 'UniformOutput', false);
        set(ax, 'XTickLabel', xlabels);
    else
        set(ax, 'XTickLabel', []);
    end

    % Remove top and right axis lines
    ax.XAxis.Color = [0.25 0.25 0.25];
    ax.YAxis.Color = [0.25 0.25 0.25];
end


% ==================================================================
% Helper: integer to Roman numeral (1-10)
% ==================================================================
function s = roman(n)
    r = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
    if n >= 1 && n <= 10
        s = r{n};
    else
        s = num2str(n);
    end
end


% Colormaps cmap_pred_gray_red and cmap_act_gray_blue live as standalone
% files in src/figures/ and are resolved via the MATLAB path.
