% fig_ablation_delta.m  —  Main-manuscript ablation figure: differences from ten-segment PAM
%
% Paired hemisphere-cluster bootstrap contrasts (B = 5000, BCa 95% CI, same
% draws for both models) from supp_ablation_bootstrap_results_mre.mat, shown
% as bars of (ten-segment PAM minus comparator). Positive = PAM better.
%
% Panel a: intraoperative cohort (blue), panel b: postoperative sub-cohort
% (orange). Comparators left to right: amplitude only (AUC only), whole-PLIC
% PAM, then the ten-segment rotation (postop only), distance, VTA and
% electric-field models. Columns: delta AUC, delta COD (percentage points).
% Asterisk: BCa 95% interval excludes zero.
%
% Leaves the figure open; with -batch also writes fig_ablation_delta_preview.png.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
S = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results_mre.mat'));  RES = S.RES;

col.intraop = [0.20 0.35 0.55];  col.postop = [0.75 0.45 0.15];
colAxis = [0.25 0.25 0.25];  colCI = [0.15 0.15 0.15];  colTxt = [0.35 0.35 0.35];  colSep = [0.80 0.80 0.80];
cohorts = {'postop', 'intraop'};  fs = 8;

% comparators: {label, cell stem, cohorts, class}  class 0 amplitude, 1 whole PLIC, 2 ten segments
comp = { 'Amplitude',               'M0_amplitude', {'intraop','postop'}, 0; ...
         'Whole PLIC',              'one_PAM',      {'intraop','postop'}, 1; ...
         'Rotation',                'seg_angle',    {'postop'},           2; ...
         'Distance',                'seg_distance', {'intraop','postop'}, 2; ...
         'VTA',                     'seg_vta',      {'intraop','postop'}, 2; ...
         'E-field',                 'seg_field',    {'intraop','postop'}, 2 };
panelTitle = {'Postoperative cohort', 'Intraoperative cohort'};
panelLetter = {'a', 'b'};
metrics = { 'AUC', '\DeltaAUC', '%.3f'; 'COD', '\DeltaCOD (percentage points)', '%.1f' };

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 12], ...
             'Name', 'Fig X  Ablation: differences from ten-segment PAM', 'NumberTitle', 'off');
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');
tl.OuterPosition = [0.01 0.06 0.99 0.94];
w = 0.62; axFirst = gobjects(1,2);

fprintf('\n%-18s %-9s %-4s %9s [%9s %9s]\n', 'PAM minus', 'cohort', 'met', 'delta', 'lo', 'hi');
for c = 1:2
    coh = cohorts{c}; cc = col.(coh);
    keep = cellfun(@(x) any(strcmp(x, coh)), comp(:,3));
    rows = comp(keep, :); n = size(rows, 1);
    for m = 1:2
        ax = nexttile(tl, (c-1)*2 + m); hold(ax, 'on');
        met = metrics{m,1};
        D = nan(n, 3);
        for i = 1:n
            if rows{i,4} == 0 && m == 2, continue; end
            q = RES(strcmp(RES.cohort, coh) & strcmp(RES.modelA, 'seg_PAM') & ...
                    strcmp(RES.modelB, rows{i,2}) & strcmp(RES.metric, met), :);
            if height(q) ~= 1, error('expected one row: %s %s %s', rows{i,1}, coh, met); end
            D(i, :) = [q.delta q.bca_lo q.bca_hi];
            fprintf('%-18s %-9s %-4s %9.4f [%9.4f %9.4f]%s\n', strrep(rows{i,1}, '\newline', ' '), coh, met, ...
                    q.delta, q.bca_lo, q.bca_hi, repmat(' *', 1, (q.bca_lo * q.bca_hi) > 0));
        end
        allv = D(:, 2:3); yl = [min([allv(:); 0]) max([allv(:); 0])];
        yr = diff(yl); yl = yl + [-0.10 0.30] * yr; yr = diff(yl);
        for i = 1:n
            e = D(i, :); if any(isnan(e)), continue; end
            switch rows{i,4}
                case 0, fc = 0.55*cc + 0.45*[1 1 1];
                case 1, fc = 0.75*cc + 0.25*[1 1 1];
                case 2, fc = cc;
            end
            patch(ax, i + [-w/2 w/2 w/2 -w/2], [0 0 e(1) e(1)], fc, 'EdgeColor', 'none');
            plot(ax, [i i], e([2 3]), '-', 'Color', colCI, 'LineWidth', 0.8);
            plot(ax, i + [-0.1 0.1; -0.1 0.1]', [e(2) e(2); e(3) e(3)]', '-', 'Color', colCI, 'LineWidth', 0.8);
            v = e(1); if abs(v) < 0.05 && m == 2, v = 0; end
            lbl = sprintf(metrics{m,3}, v); if (e(2) * e(3)) > 0, lbl = [lbl '*']; end %#ok<AGROW>
            if e(1) >= 0, ty = e(3) + 0.02*yr; va = 'bottom'; else, ty = e(2) - 0.02*yr; va = 'top'; end
            text(ax, i, ty, lbl, 'FontSize', fs - 1, 'Color', colTxt, 'HorizontalAlignment', 'center', 'VerticalAlignment', va);
        end
        if m == 2
            text(ax, 1, 0.03*yr, sprintf('not\ndefined'), 'FontSize', fs - 1, 'Color', colSep*0.8, ...
                 'FontAngle', 'italic', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        for i = 2:n
            if rows{i,4} ~= rows{i-1,4}, xline(ax, i - 0.5, '-', 'Color', colSep, 'LineWidth', 0.5); end
        end
        yline(ax, 0, '-', 'Color', colAxis, 'LineWidth', 0.6);
        xlim(ax, [0.4 n + 0.6]); ylim(ax, yl);
        set(ax, 'XTick', 1:n, 'XTickLabel', rows(:,1), 'XTickLabelRotation', 30, 'Color', 'w', 'Box', 'off', ...
                'TickDir', 'out', 'FontSize', fs, 'Layer', 'top', 'TickLength', [0.015 0.015]);
        ax.XAxis.Color = colAxis; ax.YAxis.Color = colAxis; ax.XAxis.TickLength = [0 0];
        ylabel(ax, metrics{m,2}, 'FontSize', fs, 'Color', colAxis);
        seg = find([rows{:,4}] == 2);
        text(ax, mean(seg), yl(2) - 0.015*yr, 'Ten PLIC segments', 'FontSize', fs - 1, 'Color', colAxis, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        if m == 1
            axFirst(c) = ax;
            text(ax, 0, 1.06, panelTitle{c}, 'Units', 'normalized', 'FontSize', fs + 1, ...
                 'Color', cc, 'FontWeight', 'bold', 'Clipping', 'off');
        end
    end
end

drawnow;
for c = 1:2
    p = axFirst(c).Position;
    annotation(fig, 'textbox', [max(p(1) - 0.075, 0), min(p(2) + p(4) - 0.005, 0.96), 0.03, 0.04], ...
        'String', panelLetter{c}, 'EdgeColor', 'none', 'FontSize', fs + 4, 'FontWeight', 'bold', 'Color', colAxis);
end
annotation(fig, 'textbox', [0.03 0.0 0.94 0.045], 'EdgeColor', 'none', 'FontSize', fs - 1, 'Color', colTxt, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'String', ...
    'Bars: ten-segment PAM minus comparator (positive favours PAM); whiskers: 95% BCa CI (hemisphere-cluster bootstrap); * CI excludes zero.');

if batchStartupOptionUsed
    out = fullfile(repoRoot, 'fig_ablation_delta_preview.png');
    exportgraphics(fig, out, 'Resolution', 200);
    fprintf('\npreview written: %s\n', out);
end
