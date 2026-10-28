function plot_coef_panel(ax, bt, ci, varargin)
% plot_coef_panel  Back-projected coefficients bar panel (Figure 5 / Suppl. Fig. 8 style).
%
%   plot_coef_panel(ax, bt, ci)
%   plot_coef_panel(ax, bt, ci, 'ShowXLabels', false)
%
%   ax : axes handle (caller creates the figure and decides title / ylabel)
%   bt : n × 1  back-projected coefficients, expected in paper order
%        (I = proximal / anteromedial → X = distal / posterolateral).
%        backproject_glme_cond returns the raw PCA-loading order, so callers
%        typically apply flipud(bt) before passing it in.
%   ci : n × 2  [lower, upper] 95% CIs (same row order as bt).
%
%   Name-value arguments
%     ShowXLabels (true)  draw I..X Roman-numeral tick labels
%
%   Styling: gray→red bar colours from cmap_pred_gray_red scaled to |bt|,
%   light-pink CI envelope, capped error bars, zero reference line, no
%   top/right spines.  Consistent with main Figure 4 of the manuscript.

p = inputParser;
addParameter(p, 'ShowXLabels', true, @(x) islogical(x) || isnumeric(x));
parse(p, varargin{:});
showX = logical(p.Results.ShowXLabels);

bt = bt(:);
ci_lo = ci(:, 1);
ci_hi = ci(:, 2);
nSeg  = numel(bt);
x     = 1:nSeg;

lineCol = [0.3 0.3 0.3];

% Bar colour map scaled to |bt|
cmap_coeff   = cmap_pred_gray_red(256, [1 1 1], 0);
coeff_colors = val2color_local(bt, cmap_coeff, [0 max(abs(bt))*1.05]);

hold(ax, 'on');

% CI envelope
fill(ax, [x, fliplr(x)], [ci_lo', fliplr(ci_hi')], ...
     [0.75 0.60 0.60], 'FaceAlpha', 0.20, 'EdgeColor', 'none');

% Bars
for i = 1:nSeg
    bar(ax, x(i), bt(i), 0.65, ...
        'FaceColor', coeff_colors(i,:), ...
        'EdgeColor', coeff_colors(i,:) * 0.85, ...
        'LineWidth', 0.8);
end

% Error bars with caps
for i = 1:nSeg
    plot(ax, [x(i) x(i)], [ci_lo(i) ci_hi(i)], '-', ...
         'Color', lineCol, 'LineWidth', 1.2);
    plot(ax, [x(i)-0.12 x(i)+0.12], [ci_hi(i) ci_hi(i)], '-', ...
         'Color', lineCol, 'LineWidth', 1.2);
    plot(ax, [x(i)-0.12 x(i)+0.12], [ci_lo(i) ci_lo(i)], '-', ...
         'Color', lineCol, 'LineWidth', 1.2);
end

% Zero reference line
yline(ax, 0, '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8);

% Axis formatting (no top/right spines, Roman-numeral x ticks)
set(ax, 'Color', 'w', 'Box', 'off', 'TickDir', 'out', ...
    'TickLength', [0.015 0.015], 'LineWidth', 0.8, ...
    'XLim', [0.3, nSeg + 0.7], 'XTick', x);
ax.XAxis.Color = [0.25 0.25 0.25];
ax.YAxis.Color = [0.25 0.25 0.25];

if showX
    labels = arrayfun(@(i) roman_local(i), 1:nSeg, 'UniformOutput', false);
    set(ax, 'XTickLabel', labels);
else
    set(ax, 'XTickLabel', []);
end
end


%% ── Local helpers ─────────────────────────────────────────────────────────

function colors = val2color_local(vals, cmap, clim)
vals = vals(:);
n    = size(cmap, 1);
t    = (vals - clim(1)) / (clim(2) - clim(1));
t    = max(0, min(1, t));
idx  = round(1 + t * (n - 1));
idx  = max(1, min(n, idx));
colors = cmap(idx, :);
end


function s = roman_local(n)
r = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
if n >= 1 && n <= numel(r), s = r{n}; else, s = num2str(n); end
end
