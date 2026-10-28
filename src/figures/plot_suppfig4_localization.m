function fig = plot_suppfig4_localization(dist, in_post, colPost, colOther)
% plot_suppfig4_localization  Supplementary Figure 4: electrode localization agreement.
%
%   dist     : n × 1  Euclidean distance (mm) between the planned position of
%              contact 0 (ventral contact, from intraoperative coordinates)
%              and the reconstructed position of contact 0 (from the
%              postoperative CT / Lead-DBS pipeline), per hemisphere.
%              NaN entries must already be removed.
%   in_post  : n × 1  logical; true if hemisphere belongs to the postop sub-cohort
%   colPost  : 1 × 3  RGB colour for postop-cohort hemispheres
%   colOther : 1 × 3  RGB colour for intraop-only hemispheres

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 9.5], ...
             'Name', 'Supp Fig 3 — contact 0 localization agreement');
ax  = axes(fig);
hold(ax, 'on'); box(ax, 'off');

x0       = 1;                             % single category on the x axis
xJitter  = 0.18;                          % half-width of the scatter cloud
violinHW = 0.35;                          % violin half-width

%% Violin (kernel density, symmetric mirror) — written from scratch so no extra toolbox
[f, yi] = ksdensity(dist, 'Support', 'positive', 'BoundaryCorrection', 'reflection');
f = f / max(f) * violinHW;
patch(ax, [x0 - f, fliplr(x0 + f)], [yi, fliplr(yi)], ...
      [0.88 0.88 0.88], 'EdgeColor', [0.55 0.55 0.55], 'LineWidth', 0.6, ...
      'FaceAlpha', 0.85);

%% Boxplot overlay (median + IQR, whiskers at 5th/95th percentile)
q = quantile(dist, [0.05 0.25 0.5 0.75 0.95]);
bw = 0.12;   % half-width of the box
patch(ax, x0 + bw*[-1 1 1 -1], [q(2) q(2) q(4) q(4)], 'w', ...
      'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.9, 'FaceAlpha', 0.6);
plot(ax, x0 + bw*[-1 1], [q(3) q(3)], 'Color', [0.2 0.2 0.2], 'LineWidth', 1.6);
plot(ax, [x0 x0], [q(1) q(2)], 'Color', [0.2 0.2 0.2], 'LineWidth', 0.9);
plot(ax, [x0 x0], [q(4) q(5)], 'Color', [0.2 0.2 0.2], 'LineWidth', 0.9);

%% Voxel-size reference line (1 mm)
xl = [x0 - 0.55, x0 + 0.55];
plot(ax, xl, [1 1], '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
text(ax, xl(2) - 0.03*diff(xl), 1, ' voxel size', 'FontSize', 8, ...
     'Color', [0.5 0.5 0.5], 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

%% Jittered scatter — non-postop first (back layer), postop on top (front)
rng(42, 'twister');
jit = @(n) (rand(n,1) - 0.5) * 2 * xJitter;

if any(~in_post)
    scatter(ax, x0 + jit(sum(~in_post)), dist(~in_post), 22, ...
            'MarkerFaceColor', colOther, 'MarkerEdgeColor', 'none', ...
            'MarkerFaceAlpha', 0.8);
end
if any(in_post)
    scatter(ax, x0 + jit(sum(in_post)), dist(in_post), 42, ...
            'MarkerFaceColor', colPost, 'MarkerEdgeColor', [0.1 0.1 0.1], ...
            'LineWidth', 0.5, 'MarkerFaceAlpha', 0.95);
end

%% Axes
xlim(ax, xl);
yl = [0, ceil(max(dist) * 2) / 2];           % round up to next 0.5 mm
ylim(ax, yl);
ax.XTick = x0;  ax.XTickLabel = {'All hemispheres'};
ax.TickDir = 'out';  ax.LineWidth = 0.8;
ylabel(ax, 'Contact 0 distance: planned vs. postop (mm)');

%% Stat annotation (two compact lines, top-left inside the axis)
stat = {sprintf('n = %d  |  median %.2f mm [%.2f, %.2f]', ...
                numel(dist), quantile(dist, 0.5), quantile(dist, 0.25), quantile(dist, 0.75)); ...
        sprintf('range %.2f–%.2f mm', min(dist), max(dist))};
text(ax, xl(1) + 0.03*diff(xl), yl(2) - 0.02*diff(yl), stat, ...
     'FontSize', 8, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

%% Inline legend (bottom-right).  plot-based handles render markers
%% more reliably in legends than NaN scatters.
lh1 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', colPost,  ...
           'MarkerEdgeColor', [0.1 0.1 0.1], 'MarkerSize', 7, 'LineStyle', 'none');
lh2 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', colOther, ...
           'MarkerEdgeColor', 'none',        'MarkerSize', 5, 'LineStyle', 'none');
leg = legend(ax, [lh1 lh2], ...
             {sprintf('Postop cohort (n = %d)', sum(in_post)), ...
              sprintf('Intraop only (n = %d)',  sum(~in_post))}, ...
             'Location', 'southeast', 'Box', 'off', 'FontSize', 8);
leg.ItemTokenSize = [14, 14];

set(findall(fig, '-property', 'FontName'), 'FontName', 'Helvetica');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 9);
end
