function fig = plot_suppfig3_agreement(intra_tbl, post_tbl, M_intra, M_post, colIntra, colPost)
% plot_suppfig3_agreement  Supplementary Figure 3: clinical vs. EMG threshold agreement.
%
%   intra_tbl / post_tbl : tables with columns clin_thresh, emg_thresh (mA)
%                          restricted to the intersection (both modalities,
%                          neither censored).
%   M_intra / M_post     : structs from agreement_metrics for the two cohorts.
%   colIntra / colPost   : 1×3 RGB colour for each cohort.
%
%   Layout: 1 row × 2 cols — intraop | postop, scatter only.
%   Subplot labels a/b in bold upper-left of each panel.

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17.8 9], ...
             'Name', 'Supp Fig 2 — clinical vs. EMG threshold agreement');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax1 = nexttile(tl, 1);
draw_scatter(ax1, intra_tbl.emg_thresh, intra_tbl.clin_thresh, M_intra, colIntra, ...
             'Intraoperative');
add_panel_label(ax1, 'a');

ax2 = nexttile(tl, 2);
draw_scatter(ax2, post_tbl.emg_thresh, post_tbl.clin_thresh, M_post, colPost, ...
             'Postoperative');
add_panel_label(ax2, 'b');

set(findall(fig, '-property', 'FontName'), 'FontName', 'Helvetica');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 9);
end


%% ── Scatter (clinical vs. EMG) ─────────────────────────────────────────────
function draw_scatter(ax, xv, yv, M, col, ttl)
hold(ax, 'on'); box(ax, 'off');

% Common axis range rounded up to nearest 0.5
lim = ceil(max([xv; yv]) * 2) / 2;
xl = [0, lim];

% Identity line
plot(ax, xl, xl, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);

% Linear regression with 95% CI band
lm = fitlm(xv, yv);
xg = linspace(xl(1), xl(2), 100)';
[yh, yci] = predict(lm, xg);
patch(ax, [xg; flipud(xg)], [yci(:,1); flipud(yci(:,2))], col, ...
      'FaceAlpha', 0.15, 'EdgeColor', 'none');
plot(ax, xg, yh, '-', 'Color', col, 'LineWidth', 1.4);

% Points
scatter(ax, xv, yv, 18, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.7);

axis(ax, 'equal');
xlim(ax, xl); ylim(ax, xl);
xlabel(ax, 'EMG threshold (mA)');
ylabel(ax, 'Clinical threshold (mA)');
title(ax, ttl, 'FontWeight', 'normal');

% Annotation box (bottom right)
txt = {sprintf('r = %.2f [%.2f, %.2f]', M.r, M.r_lo, M.r_hi), ...
       sprintf('bias = %.2f mA', M.bias)};
text(ax, xl(2) - 0.04*diff(xl), xl(1) + 0.04*diff(xl), txt, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
     'FontSize', 8);

ax.TickDir  = 'out';
ax.LineWidth = 0.8;
end


%% ── Utility ───────────────────────────────────────────────────────────────
function add_panel_label(ax, lbl)
text(ax, -0.14, 1.05, lbl, 'Units', 'normalized', ...
     'FontWeight', 'bold', 'FontSize', 11, ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
end
