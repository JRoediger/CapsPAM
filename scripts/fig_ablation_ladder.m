% fig_ablation_ladder.m  —  Absolute performance of every ablation model (main figure candidate)
%
% Panel a: intraoperative cohort, panel b: postoperative sub-cohort.
% One row per model specification, ordered by increasing biophysical detail:
%   amplitude only; whole-PLIC distance / VTA / field / PAM;
%   ten-segment rotation (postop only) / distance / VTA / field / PAM.
% Columns: AUC, COD, MAE, within-level ranking (postop only, lowest-threshold
% directional contact). Each marker is the out-of-fold point estimate with its
% hemisphere-cluster bootstrap 95% CI (BCa, B = 5000, from
% supp_ablation_bootstrap_results_mre.mat; ranking CIs from
% supp_ablation_ranking_cis.mat, same clustering).
%
% Dashed line: ten-segment PAM value. Asterisk: paired contrast against
% ten-segment PAM (same bootstrap draws) has a BCa 95% interval excluding zero,
% taken from supp_ablation_pairwise_matrix.mat. No paired contrast exists for
% the ranking column, so it carries no asterisks.
%
% Amplitude only has no COD / MAE (one threshold per lead) and a tie-ordered
% ranking, so those cells stay empty. Rotation is undefined intraoperatively.
% MAE axes are reversed so that better is to the right in every panel.
%
% Colours: intraop blue / postop orange as in Figs 1, 2 and Suppl. Figs 2, 3, 6.
% Leaves the figure open; with -batch also writes fig_ablation_ladder_preview.png.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

S = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results_mre.mat'));  boot = S.boot;
R = load(fullfile(repoRoot, 'supp_ablation_ranking_cis.mat'));            RANK = R.RANK;
M = load(fullfile(repoRoot, 'supp_ablation_pairwise_matrix.mat'));        PW = M.PW;

col.intraop = [0.20 0.35 0.55];  col.postop = [0.75 0.45 0.15];
colAxis = [0.25 0.25 0.25];  colRef = [0.6 0.6 0.6];  colSep = [0.85 0.85 0.85];

% {label, cell stem, cohorts, group}
models = { 'Amplitude only',  'M0_amplitude', {'intraop','postop'}, 0; ...
           'Distance',        'one_distance', {'intraop','postop'}, 1; ...
           'VTA',             'one_vta',      {'intraop','postop'}, 1; ...
           'Electric field',  'one_field',    {'intraop','postop'}, 1; ...
           'PAM',             'one_PAM',      {'intraop','postop'}, 1; ...
           'Rotation',        'seg_angle',    {'postop'},           2; ...
           'Distance',        'seg_distance', {'intraop','postop'}, 2; ...
           'VTA',             'seg_vta',      {'intraop','postop'}, 2; ...
           'Electric field',  'seg_field',    {'intraop','postop'}, 2; ...
           'PAM',             'seg_PAM',      {'intraop','postop'}, 2 };
groupName = {'', 'Whole PLIC', 'Ten PLIC segments'};
nM = size(models, 1);
ref = find(strcmp(models(:,2), 'seg_PAM'));
pwRef = find(strcmp(PW.models, 'seg_PAM'));

% metric columns: {name, xlabel, boot index (0 = ranking), scale}
metrics = { 'AUC',     'AUC',                       1, 1;   ...
            'COD',     'COD (%)',                   2, 100; ...
            'MAE',     'MAE (mA)',                  3, 1;   ...
            'Ranking', 'Within-level ranking (%)',  0, 1 };
cohorts = {'postop', 'intraop'};
panelLetter = {'a', 'b'};
panelTitle = {'Postoperative cohort', 'Intraoperative cohort'};

% ---- assemble ---------------------------------------------------------------
fprintf('\n%-16s %-14s %-9s %-8s %9s [%9s %9s]  vs PAM\n', 'model', 'cell', 'cohort', 'metric', 'est', 'lo', 'hi');
V   = nan(nM, 2, size(metrics,1), 3);    % model x cohort x metric x [est lo hi]
SIG = false(nM, 2, size(metrics,1));     % paired contrast vs ten-segment PAM excludes zero
for i = 1:nM
    for c = 1:2
        coh = cohorts{c};
        if ~any(strcmp(models{i,3}, coh)), continue; end
        cell_ = matlab.lang.makeValidName(sprintf('%s_%s', models{i,2}, coh));
        pwRow = find(strcmp(PW.models, models{i,2}));
        for m = 1:size(metrics,1)
            k = metrics{m,3}; sc = metrics{m,4};
            if k == 0
                if strcmp(coh, 'intraop') || models{i,4} == 0, continue; end
                q = RANK(strcmp(RANK.cell, cell_) & strcmp(RANK.mode, 'bottom'), :);
                if isempty(q), continue; end
                est = q.acc_pct; lo = q.ci_lo; hi = q.ci_hi;
            else
                if models{i,4} == 0 && k > 1, continue; end
                if ~isfield(boot, cell_), continue; end
                b = boot.(cell_);
                est = b.pt(k) * sc;
                [lo, hi] = local_bca(b.bs(:,k) * sc, est, b.jk(:,k) * sc, 0.05);
                if i ~= ref
                    SIG(i, c, m) = PW.(coh).(metrics{m,1}).sig(pwRow, pwRef);
                end
            end
            V(i, c, m, :) = [est lo hi];
            fprintf('%-16s %-14s %-9s %-8s %9.3f [%9.3f %9.3f]  %s\n', models{i,1}, models{i,2}, coh, ...
                metrics{m,1}, est, lo, hi, repmat('*', 1, SIG(i, c, m)));
        end
    end
end

% ---- figure -----------------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 20], ...
             'Name', 'Fig X  Ablation performance ladder', 'NumberTitle', 'off');
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'loose');
fs = 8;
yOf = @(i) nM + 1 - i;

for c = 1:2
    coh = cohorts{c}; cc = col.(coh);
    for m = 1:size(metrics,1)
        ax = nexttile(tl, (c-1)*4 + m); hold(ax, 'on');
        vals = V(:, c, m, :);
        if all(isnan(vals(:)))
            axis(ax, 'off');
            text(ax, 0.5, 0.5, sprintf('not applicable\n(single contact)'), 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center', 'FontSize', fs, 'Color', colRef);
            continue;
        end
        xr = [min(vals(:), [], 'omitnan') max(vals(:), [], 'omitnan')];
        pad = 0.12 * diff(xr); xr = xr + [-pad pad];
        if strcmp(metrics{m,1}, 'Ranking'), xr(2) = min(xr(2), 100); end
        rev = strcmp(metrics{m,1}, 'MAE');
        for i = 2:nM
            if models{i,4} ~= models{i-1,4}
                yline(ax, yOf(i) + 0.5, '-', 'Color', colSep, 'LineWidth', 0.6);
            end
        end
        r = V(ref, c, m, 1);
        if ~isnan(r), xline(ax, r, '--', 'Color', cc, 'LineWidth', 0.7, 'Alpha', 0.6); end
        if strcmp(metrics{m,1}, 'Ranking'), xline(ax, 43.6, ':', 'Color', colRef, 'LineWidth', 0.8); end
        for i = 1:nM
            e = squeeze(V(i, c, m, :));
            if any(isnan(e)), continue; end
            y = yOf(i);
            plot(ax, e([2 3]), [y y], '-', 'Color', cc, 'LineWidth', 1.2);
            plot(ax, e(1), y, 'o', 'MarkerSize', 5, 'MarkerFaceColor', cc, 'MarkerEdgeColor', cc);
            if SIG(i, c, m)
                if rev, xs = e(2) - 0.03*diff(xr); else, xs = e(3) + 0.03*diff(xr); end
                text(ax, xs, y, '*', 'Color', colAxis, 'FontSize', fs + 3, ...
                     'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
            end
        end
        xlim(ax, xr); ylim(ax, [0.4 nM + 0.6]);
        set(ax, 'YTick', 1:nM, 'YTickLabel', flip(models(:,1)), 'Color', 'w', 'Box', 'off', ...
                'TickDir', 'out', 'FontSize', fs, 'Layer', 'top');
        ax.XAxis.Color = colAxis; ax.YAxis.Color = colAxis;
        if rev, set(ax, 'XDir', 'reverse'); end
        if m > 1, set(ax, 'YTickLabel', []); end
        xlabel(ax, metrics{m,2}, 'FontSize', fs, 'Color', colAxis);
        if m == 1
            for g = 1:2
                rows = find([models{:,4}] == g);
                text(ax, -0.62, (mean(yOf(rows)) - 0.4) / (nM + 0.2), groupName{g+1}, 'Units', 'normalized', ...
                     'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', fs, 'FontWeight', 'bold', ...
                     'Color', colAxis, 'Clipping', 'off');
            end
            text(ax, -0.75, 1.03, panelLetter{c}, 'Units', 'normalized', 'FontSize', fs + 4, ...
                 'FontWeight', 'bold', 'Color', colAxis, 'Clipping', 'off');
            text(ax, 0, 1.03, panelTitle{c}, 'Units', 'normalized', 'FontSize', fs + 1, ...
                 'Color', cc, 'FontWeight', 'bold', 'Clipping', 'off');
        end
    end
end

% ---- legend -----------------------------------------------------------------
ax = nexttile(tl, 1);
h(1) = plot(ax, NaN, NaN, '--', 'Color', colAxis, 'LineWidth', 0.7);
h(2) = plot(ax, NaN, NaN, ':',  'Color', colRef,  'LineWidth', 0.8);
h(3) = plot(ax, NaN, NaN, 'w.', 'MarkerSize', 0.1);
lg = legend(h, {'ten-segment PAM', 'chance (ranking)', ...
                '* paired contrast vs ten-segment PAM, 95% BCa CI excludes zero'}, ...
            'FontSize', fs, 'TextColor', colAxis, 'Box', 'off', 'NumColumns', 3);
lg.Layout.Tile = 'south';

if batchStartupOptionUsed
    out = fullfile(repoRoot, 'fig_ablation_ladder_preview.png');
    exportgraphics(fig, out, 'Resolution', 200);
    fprintf('\npreview written: %s\n', out);
end

%% ---- local functions ---------------------------------------------------------
function [lo, hi] = local_bca(v, theta, jkv, alpha)
% identical to supp_ablation_bootstrap.m
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv) < 3, lo = NaN; hi = NaN; return; end
z0 = norminv(max(min(mean(v < theta), 1-1e-6), 1e-6));
jbar = mean(jkv);
num = sum((jbar - jkv).^3);
den = 6*(sum((jbar - jkv).^2))^1.5;
acc = 0; if den ~= 0, acc = num/den; end
za = norminv(alpha/2); zb = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+za)/(1 - acc*(z0+za)));
a2 = normcdf(z0 + (z0+zb)/(1 - acc*(z0+zb)));
a1 = max(min(a1, 0.999), 0.001); a2 = max(min(a2, 0.999), 0.001);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
