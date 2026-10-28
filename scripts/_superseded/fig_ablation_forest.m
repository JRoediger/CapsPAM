% fig_ablation_forest.m  —  Forest plot of the ablation analysis (main figure, revision)
%
% Paired hemisphere-cluster bootstrap contrasts (B = 5000, BCa 95% CI, same
% draws for A and B) from supp_ablation_bootstrap_results_mre.mat (COD, MAE,
% AUC) and supp_wpe_brier_forest.mat (Brier skill score).
%
% Row group A  "Anatomical segmentation": ten-segment minus whole-PLIC version
%              of the same feature (distance, VTA, electric field, PAM).
% Row group B  "Full model minus simpler predictor": PAM minus rotation
%              (postop only; undefined intraop), distance, VTA, electric field.
% Columns      COD (percentage points), MAE (mA), AUC, Brier skill score.
%
% Colour convention: intraop blue / postop orange, identical to Figs 1, 2 and
% Suppl. Figs 2, 3, 6. Filled marker = BCa interval excludes zero; open marker
% = includes zero. Grey band marks the side favouring the row model (positive
% for COD, AUC, BSS; negative for MAE, where lower is better). Deltas keep the
% raw sign used in Results 2.6.
%
% Leaves the figure open for export. When run with -batch, additionally writes
% a PNG preview next to the repo root so the layout can be checked headlessly.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

S = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results_mre.mat'));  RES = S.RES;
F = load(fullfile(repoRoot, 'supp_wpe_brier_forest.mat'));                 BSS = F.FOREST;

col.intraop = [0.20 0.35 0.55];  col.postop = [0.75 0.45 0.15];
colAxis = [0.25 0.25 0.25];  colZero = [0.55 0.55 0.55];  colBand = [0.94 0.94 0.94];

% ---- row specification -----------------------------------------------------
% {label, modelA, modelB, type, bssSlugStem, cohorts}
grpA = { 'Distance',       'seg_distance', 'one_distance', 'gradient',    'distance', {'intraop','postop'}; ...
         'VTA',            'seg_vta',      'one_vta',      'gradient',    'vta',      {'intraop','postop'}; ...
         'Electric field', 'seg_field',    'one_field',    'gradient',    'field',    {'intraop','postop'}; ...
         'PAM',            'seg_PAM',      'one_PAM',      'gradient',    'PAM',      {'intraop','postop'} };
grpB = { 'Rotation',       'seg_PAM', 'seg_angle',    'incremental', 'angle',    {'postop'}; ...
         'Distance',       'seg_PAM', 'seg_distance', 'incremental', 'distance', {'intraop','postop'}; ...
         'VTA',            'seg_PAM', 'seg_vta',      'incremental', 'vta',      {'intraop','postop'}; ...
         'Electric field', 'seg_PAM', 'seg_field',    'incremental', 'field',    {'intraop','postop'} };
groups = {grpA, 'Ten segments minus whole PLIC'; grpB, 'PAM minus simpler predictor'};
bssPrefix = struct('gradient', 'gb', 'incremental', 'ib');
bssCoh    = struct('intraop', 'intra', 'postop', 'posto');   % slug fragments used in supp_wpe_brier_forest
bssCohIB  = struct('intraop', 'intra', 'postop', 'post');

metrics = { 'COD', '\DeltaCOD (percentage points)', +1; ...
            'MAE', '\DeltaMAE (mA)',                -1; ...
            'AUC', '\DeltaAUC',                     +1; ...
            'BSS', '\DeltaBrier skill score',       +1 };

% ---- assemble ---------------------------------------------------------------
fprintf('\n%-30s %-9s %-4s %9s [%9s %9s]\n', 'row', 'cohort', 'met', 'delta', 'lo', 'hi');
D = struct([]);  k = 0;
for g = 1:2
    rows = groups{g,1};
    for r = 1:size(rows,1)
        for c = rows{r,6}
            coh = c{1};
            for m = 1:size(metrics,1)
                met = metrics{m,1};
                if strcmp(met, 'BSS')
                    if strcmp(rows{r,4}, 'gradient'), cf = bssCoh.(coh); else, cf = bssCohIB.(coh); end
                    slug = sprintf('%s-%s-%s', bssPrefix.(rows{r,4}), cf, rows{r,5});
                    q = BSS(strcmp(BSS.slug, slug), :);
                    if isempty(q), error('missing BSS row %s', slug); end
                    d = q.dBSS; lo = q.lo; hi = q.hi;
                else
                    q = RES(strcmp(RES.cohort, coh) & strcmp(RES.modelA, rows{r,2}) & ...
                            strcmp(RES.modelB, rows{r,3}) & strcmp(RES.metric, met), :);
                    if height(q) ~= 1, error('expected one RES row for %s %s %s', rows{r,1}, coh, met); end
                    d = q.delta; lo = q.bca_lo; hi = q.bca_hi;
                end
                k = k + 1;
                D(k).group = g; D(k).row = r; D(k).label = rows{r,1}; D(k).cohort = coh;
                D(k).metric = met; D(k).delta = d; D(k).lo = lo; D(k).hi = hi;
                D(k).sig = (lo * hi) > 0;
                fprintf('%-30s %-9s %-4s %9.4f [%9.4f %9.4f]%s\n', ...
                    sprintf('%s: %s', groups{g,2}, rows{r,1}), coh, met, d, lo, hi, repmat(' *', 1, D(k).sig));
            end
        end
    end
end

% ---- figure -----------------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 11], ...
             'Name', 'Fig X  Ablation forest plot', 'NumberTitle', 'off');
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
off = 0.18;   % vertical offset of the two cohorts within one row
fs = 8;

for g = 1:2
    nRows = size(groups{g,1}, 1);
    for m = 1:size(metrics,1)
        ax = nexttile(tl, (g-1)*4 + m); hold(ax, 'on');
        sel = D([D.group] == g & strcmp({D.metric}, metrics{m,1}));
        xr = [min([sel.lo]) max([sel.hi])];
        pad = 0.08 * diff(xr); xr = [min(xr(1), 0) - pad, max(xr(2), 0) + pad];
        % band on the side favouring the row model
        if metrics{m,3} > 0, bx = [0 xr(2)]; else, bx = [xr(1) 0]; end
        patch(ax, bx([1 2 2 1]), [0.3 0.3 nRows+0.7 nRows+0.7], colBand, 'EdgeColor', 'none');
        xline(ax, 0, '-', 'Color', colZero, 'LineWidth', 0.8);
        for s = sel
            y = (nRows + 1 - s.row) + off * (2*strcmp(s.cohort, 'postop') - 1);   % postop above intraop
            cc = col.(s.cohort);
            plot(ax, [s.lo s.hi], [y y], '-', 'Color', cc, 'LineWidth', 1.2);
            if s.sig, mf = cc; else, mf = 'w'; end
            plot(ax, s.delta, y, 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', mf, ...
                 'MarkerEdgeColor', cc, 'LineWidth', 1.0);
        end
        xlim(ax, xr); ylim(ax, [0.3 nRows + 0.7]);
        set(ax, 'YTick', 1:nRows, 'YTickLabel', flip(groups{g,1}(:,1)), 'Color', 'w', ...
                'Box', 'off', 'TickDir', 'out', 'FontSize', fs, 'Layer', 'top');
        ax.XAxis.Color = colAxis; ax.YAxis.Color = colAxis;
        if m > 1, set(ax, 'YTickLabel', []); end
        if m == 1, ylabel(ax, groups{g,2}, 'FontSize', fs, 'Color', colAxis, 'FontWeight', 'bold'); end
        if g == 2, xlabel(ax, metrics{m,2}, 'FontSize', fs, 'Color', colAxis); end
        if g == 1, title(ax, metrics{m,1}, 'FontSize', fs + 1, 'Color', colAxis, 'FontWeight', 'normal'); end
    end
end

% ---- legend (dummy handles) -------------------------------------------------
ax = nexttile(tl, 5);
h = gobjects(1,4);
h(1) = plot(ax, NaN, NaN, '-o', 'Color', col.postop,  'MarkerFaceColor', col.postop,  'MarkerEdgeColor', col.postop,  'LineWidth', 1.2, 'MarkerSize', 5.5);
h(2) = plot(ax, NaN, NaN, '-o', 'Color', col.intraop, 'MarkerFaceColor', col.intraop, 'MarkerEdgeColor', col.intraop, 'LineWidth', 1.2, 'MarkerSize', 5.5);
h(3) = plot(ax, NaN, NaN, 'o', 'Color', colAxis, 'MarkerFaceColor', colAxis, 'MarkerSize', 5.5);
h(4) = plot(ax, NaN, NaN, 'o', 'Color', colAxis, 'MarkerFaceColor', 'w',     'MarkerSize', 5.5);
lg = legend(h, {'postoperative', 'intraoperative', '95% CI excludes 0', '95% CI includes 0'}, ...
            'FontSize', fs, 'TextColor', colAxis, 'Box', 'off', 'NumColumns', 4);
lg.Layout.Tile = 'south';

if batchStartupOptionUsed
    out = fullfile(repoRoot, 'fig_ablation_forest_preview.png');
    exportgraphics(fig, out, 'Resolution', 200);
    fprintf('\npreview written: %s\n', out);
end
