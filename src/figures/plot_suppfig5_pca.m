function fig = plot_suppfig5_pca(k_vals, metric, explained, cumvar, k_star, accent)
% plot_suppfig5_pca  Supplementary Figure 5: PCA component selection.
%
%   Panel a — pooled LOOCV R² (COD, percent) vs. number of retained PCs.
%   Panel b — per-component + cumulative variance explained.
%
%   k_vals    : 1 × K vector of candidate PC counts (typically 1:10)
%   metric    : 1 × K pooled LOOCV performance metric per k (R² in %)
%   explained : 1 × K per-component variance explained (%)
%   cumvar    : 1 × K cumulative variance explained (%)
%   k_star    : highlighted PC count (typically 4 — the paper choice)
%   accent    : 1 × 3 accent colour for markers/lines

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 8], ...
             'Name', 'Supp Fig 4 — PCA component selection');
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

%% Panel a — R² vs. k
ax1 = nexttile(tl, 1);
hold(ax1, 'on'); box(ax1, 'off');

% Line + markers
plot(ax1, k_vals, metric, '-', 'Color', accent, 'LineWidth', 1.4);
scatter(ax1, k_vals, metric, 36, 'MarkerFaceColor', accent, ...
        'MarkerEdgeColor', 'none');

% Dashed reference at the maximum
[mmax, imax] = max(metric);
plot(ax1, [k_vals(1)-0.5, k_vals(end)+0.5], [mmax mmax], ...
     '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
text(ax1, k_vals(end)+0.3, mmax, sprintf('max %.1f%% (k=%d) ', mmax, k_vals(imax)), ...
     'FontSize', 8, 'Color', [0.4 0.4 0.4], 'VerticalAlignment', 'bottom', ...
     'HorizontalAlignment', 'right');

% Highlight k = k_star
ii = find(k_vals == k_star, 1);
if ~isempty(ii)
    scatter(ax1, k_star, metric(ii), 110, 'MarkerFaceColor', accent, ...
            'MarkerEdgeColor', [0.1 0.1 0.1], 'LineWidth', 0.8);
    text(ax1, k_star, metric(ii) - 1, sprintf('k = %d retained', k_star), ...
         'FontSize', 9, 'FontWeight', 'bold', ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end

% Axes — round to nearest 5 percentage points below/above, with headroom
xlim(ax1, [k_vals(1)-0.5, k_vals(end)+0.5]);
ax1.XTick = k_vals;
ymin = floor(min(metric) / 5) * 5 - 2;
ymax = ceil(max(metric)  / 5) * 5 + 2;
ylim(ax1, [ymin, ymax]);
xlabel(ax1, 'Number of retained principal components');
ylabel(ax1, 'Pooled LOOCV R² (COD, %)');
title(ax1,  'Threshold prediction performance', 'FontWeight', 'normal');
ax1.TickDir  = 'out';
ax1.LineWidth = 0.8;

add_panel_label(ax1, 'a');

%% Panel b — variance explained
ax2 = nexttile(tl, 2);
hold(ax2, 'on'); box(ax2, 'off');

% Bars: per-component variance (light gray)
bar(ax2, k_vals, explained, 0.7, 'FaceColor', [0.82 0.82 0.82], ...
    'EdgeColor', [0.5 0.5 0.5], 'LineWidth', 0.6);

% Line + markers: cumulative variance
plot(ax2, k_vals, cumvar, '-', 'Color', accent, 'LineWidth', 1.4);
scatter(ax2, k_vals, cumvar, 36, 'MarkerFaceColor', accent, ...
        'MarkerEdgeColor', 'none');

% 98% reference + highlighted k = k_star
xl_b = [k_vals(1)-0.5, k_vals(end)+0.5];
plot(ax2, xl_b, [98 98], '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);

ii = find(k_vals == k_star, 1);
if ~isempty(ii)
    plot(ax2, [k_star k_star], [0 cumvar(ii)], ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8);
    scatter(ax2, k_star, cumvar(ii), 110, 'MarkerFaceColor', accent, ...
            'MarkerEdgeColor', [0.1 0.1 0.1], 'LineWidth', 0.8);
    text(ax2, k_star + 0.2, cumvar(ii), ...
         sprintf('  %d PCs: %.1f%%', k_star, cumvar(ii)), ...
         'FontSize', 9, 'FontWeight', 'bold', ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

% Axes
xlim(ax2, xl_b);  ax2.XTick = k_vals;  ylim(ax2, [0 100]);
xlabel(ax2, 'Number of principal components');
ylabel(ax2, 'Variance explained (%)');
title(ax2,  'PCA variance', 'FontWeight', 'normal');
ax2.TickDir  = 'out';
ax2.LineWidth = 0.8;

% Inline legend for bars vs. line
lh_bar  = bar(ax2, NaN, NaN, 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', [0.5 0.5 0.5]);
lh_line = plot(ax2, NaN, NaN, '-o', 'Color', accent, ...
               'MarkerFaceColor', accent, 'MarkerEdgeColor', 'none', 'LineWidth', 1.4);
leg = legend(ax2, [lh_bar lh_line], {'Per component', 'Cumulative'}, ...
             'Location', 'east', 'Box', 'off', 'FontSize', 8);
leg.ItemTokenSize = [14, 14];

add_panel_label(ax2, 'b');

set(findall(fig, '-property', 'FontName'), 'FontName', 'Helvetica');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 9);
end


%% ── Utility ───────────────────────────────────────────────────────────────
function add_panel_label(ax, lbl)
text(ax, -0.14, 1.05, lbl, 'Units', 'normalized', ...
     'FontWeight', 'bold', 'FontSize', 11, ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
end
