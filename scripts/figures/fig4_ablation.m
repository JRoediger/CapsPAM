% fig4_ablation.m  —  Ablation: ten-segment PAM minus each simpler model
%
% Layout: 2 x 2 panels.  Rows = metric (top: COD in percentage points; bottom:
% AUC).  Columns = question (left: anatomical resolution; right: biophysical
% detail).  X tick labels only on the bottom row; the columns of the two rows
% are aligned so the labels serve both.
%
%   Left   Anatomical resolution: PAM minus amplitude only (AUC only; empty
%          slot in the COD row), minus rotation (postop only), and minus the
%          whole-PLIC version of each feature set (distance, VTA, electric
%          field, PAM).
%   Right  Biophysical detail: PAM minus the ten-segment distance, VTA and
%          electric-field models (same ten-feature / PCA / GLME / LOPO pipeline).
%
% Every bar is ten-segment PAM minus the named model, from the all-pairs paired
% hemisphere-cluster bootstrap (supp_ablation_pairwise_matrix.mat, B = 5000,
% BCa 95% CI, shared draws). Postop orange (left bar), intraop blue (right bar).
%
% sharedY = true  : one y scale per metric row, y tick labels on the left panel
%                   only (as requested; costs the right panel resolution).
% sharedY = false : each panel keeps its own y scale and tick labels.
%
% Leaves the figure open; with -batch also writes fig_ablation_delta_split_preview.png.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
M0 = load(fullfile(ckDir, 'supp_ablation_pairwise_matrix.mat'));  PW = M0.PW;
if ~exist('sharedY', 'var'), sharedY = false; end

col.intraop = [0.20 0.35 0.55];  col.postop = [0.75 0.45 0.15];
colAxis = [0.25 0.25 0.25];  colCI = [0.15 0.15 0.15];  colTxt = [0.35 0.35 0.35];  colSep = [0.80 0.80 0.80];
cohorts = {'postop', 'intraop'};  fs = 8;

% columns: {label, model B (bar = seg_PAM minus B), cohorts}
colsA = { 'Amplitude',             'M0_amplitude', {'intraop','postop'}; ...   % AUC only
          'Rotation',              'seg_angle',    {'postop'}; ...
          'Distance (whole PLIC)', 'one_distance', {'intraop','postop'}; ...
          'VTA (whole PLIC)',      'one_vta',      {'intraop','postop'}; ...
          'E-field (whole PLIC)',  'one_field',    {'intraop','postop'}; ...
          'PAM (whole PLIC)',      'one_PAM',      {'intraop','postop'} };
colsB = { 'Distance',              'seg_distance', {'intraop','postop'}; ...
          'VTA',                   'seg_vta',      {'intraop','postop'}; ...
          'E-field',               'seg_field',    {'intraop','postop'} };
groups = {colsA, colsB};
groupTitle = {'Anatomical resolution', 'Biophysical detail'};
groupLetter = {'a', 'b'};
nonAnat = {'M0_amplitude', 'seg_angle'};
metrics = { 'COD', '\DeltaCOD (percentage points)'; 'AUC', '\DeltaAUC' };   % top row first
iPAM = find(strcmp(PW.models, 'seg_PAM'));

% ---- gather -----------------------------------------------------------------
fprintf('\n%-24s %-9s %-4s %9s [%9s %9s]\n', 'PAM minus', 'cohort', 'met', 'delta', 'lo', 'hi');
D = cell(2, 2);   % {metric row, group} -> n x cohort x [delta lo hi]
for m = 1:2
    met = metrics{m,1};
    for g = 1:2
        cols = groups{g}; n = size(cols, 1); X = nan(n, 2, 3);
        for i = 1:n
            if strcmp(cols{i,2}, 'M0_amplitude') && strcmp(met, 'COD'), continue; end
            ib = find(strcmp(PW.models, cols{i,2}));
            for c = 1:2
                coh = cohorts{c};
                if ~any(strcmp(cols{i,3}, coh)), continue; end
                Mx = PW.(coh).(met);
                X(i, c, :) = [Mx.delta(iPAM, ib) Mx.lo(iPAM, ib) Mx.hi(iPAM, ib)];
                fprintf('%-24s %-9s %-4s %9.4f [%9.4f %9.4f]%s\n', cols{i,1}, coh, met, X(i,c,1), X(i,c,2), X(i,c,3), ...
                        repmat(' *', 1, Mx.sig(iPAM, ib)));
            end
        end
        D{m, g} = X;
    end
end

% ---- figure -----------------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 12], ...
             'Name', 'Fig X  Ablation: PAM minus simpler models', 'NumberTitle', 'off');
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'loose');   % left group spans 2 tiles
tl.OuterPosition = [0.01 0.10 0.99 0.90];
w = 0.34; dx = 0.19;
AX = gobjects(2, 2);
for m = 1:2
    % y limits: per row (shared) or per panel
    for g = 1:2
        if g == 1, ax = nexttile(tl, (m-1)*3 + 1, [1 2]); else, ax = nexttile(tl, (m-1)*3 + 3); end
        hold(ax, 'on'); AX(m, g) = ax;
        cols = groups{g}; n = size(cols, 1); X = D{m, g};
        if sharedY, src = cat(1, D{m,1}(:), D{m,2}(:)); else, src = X(:); end
        src = src(~isnan(src));
        yl = [min([src; 0]) max([src; 0])]; yr = diff(yl); yl = yl + [-0.06 0.08] * yr; yr = diff(yl);
        for i = 1:n
            for c = 1:2
                e = squeeze(X(i, c, :)); if any(isnan(e)), continue; end
                x = i + dx * (2*c - 3); cc = col.(cohorts{c});
                patch(ax, x + [-w/2 w/2 w/2 -w/2], [0 0 e(1) e(1)], cc, 'EdgeColor', 'none');
                plot(ax, [x x], e([2 3]), '-', 'Color', colCI, 'LineWidth', 0.8);
                plot(ax, x + [-0.08 0.08; -0.08 0.08]', [e(2) e(2); e(3) e(3)]', '-', 'Color', colCI, 'LineWidth', 0.8);
            end
        end
        nsep = sum(ismember(cols(:,2), nonAnat));
        if nsep > 0 && nsep < n, xline(ax, nsep + 0.5, '-', 'Color', colSep, 'LineWidth', 0.5); end
        yline(ax, 0, '-', 'Color', colAxis, 'LineWidth', 0.6);
        xlim(ax, [0.4 n + 0.6]); ylim(ax, yl);
        set(ax, 'XTick', 1:n, 'XTickLabel', cols(:,1), 'XTickLabelRotation', 30, 'Color', 'w', 'Box', 'off', ...
                'TickDir', 'out', 'FontSize', fs, 'Layer', 'top', 'TickLength', [0.015 0.015]);
        ax.XAxis.Color = colAxis; ax.YAxis.Color = colAxis; ax.XAxis.TickLength = [0 0];
        if m == 1, set(ax, 'XTickLabel', []); end                       % labels on the bottom row only
        if g == 1 || ~sharedY
            ylabel(ax, metrics{m,2}, 'FontSize', fs, 'Color', colAxis);
        else
            set(ax, 'YTickLabel', []);
        end
        if m == 1
            text(ax, 0, 1.06, groupTitle{g}, 'Units', 'normalized', 'FontSize', fs + 1, ...
                 'Color', colAxis, 'FontWeight', 'bold', 'Clipping', 'off', 'VerticalAlignment', 'bottom');
        end
    end
end

for g = 1:2   % panel letters on the title line, left of the title
    text(AX(1, g), -0.10 - 0.10*(g == 2), 1.06, groupLetter{g}, 'Units', 'normalized', ...
         'FontSize', fs + 4, 'FontWeight', 'bold', 'Color', colAxis, 'Clipping', 'off', ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
end
ax = AX(1, 1);
h(1) = patch(ax, NaN, NaN, col.postop,  'EdgeColor', 'none');
h(2) = patch(ax, NaN, NaN, col.intraop, 'EdgeColor', 'none');
lg = legend(h, {'postoperative cohort', 'intraoperative cohort'}, 'FontSize', fs, 'TextColor', colAxis, ...
            'Box', 'off', 'NumColumns', 2);
lg.Layout.Tile = 'south';
annotation(fig, 'textbox', [0.03 0.0 0.94 0.045], 'EdgeColor', 'none', 'FontSize', fs - 1, 'Color', colTxt, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'String', ...
    {'All bars: ten-segment PAM minus the named model; positive favours PAM. Amplitude only: AUC only.', ...
     'Whiskers: 95% BCa CI (hemisphere-cluster bootstrap).'});

if batchStartupOptionUsed
    outDir = fullfile(repoRoot, 'results', 'fig4_ablation'); if ~exist(outDir, 'dir'), mkdir(outDir); end
    out = fullfile(outDir, 'fig4_ablation_preview.png');
    exportgraphics(fig, out, 'Resolution', 200);
    fprintf('\npreview written: %s\n', out);
end
