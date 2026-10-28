% fig_ablation_main.m  —  Main-manuscript ablation figure (AUC and COD, both cohorts)
%
% Horizontal bars of the absolute out-of-fold performance of each model
% specification, with hemisphere-cluster bootstrap 95% BCa intervals (B = 5000,
% supp_ablation_bootstrap_results_mre.mat). Rows, top to bottom:
%   amplitude only (reference, grey)
%   PAM, whole PLIC (single whole-structure activation value; light tint)
%   ten PLIC segments: rotation (postop only), distance, VTA, electric field, PAM
% Asterisks mark rows whose paired contrast against ten-segment PAM (same
% bootstrap draws) has a BCa 95% interval excluding zero
% (supp_ablation_pairwise_matrix.mat). Direction is read from the bars.
%
% Panel a: intraoperative cohort (blue), panel b: postoperative sub-cohort
% (orange); columns: AUC (baseline 0.5 = chance) and COD (baseline 0).
% Amplitude only has no COD (one threshold per lead).
%
% Leaves the figure open; with -batch also writes fig_ablation_main_preview.png.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

S = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results_mre.mat'));  boot = S.boot;
M = load(fullfile(repoRoot, 'supp_ablation_pairwise_matrix.mat'));        PW = M.PW;

col.intraop = [0.20 0.35 0.55];  col.postop = [0.75 0.45 0.15];
colAxis = [0.25 0.25 0.25];  colRef = [0.62 0.62 0.62];  colCI = [0.15 0.15 0.15];
colSep = [0.80 0.80 0.80];   colTxt = [0.35 0.35 0.35];

% {label, cell stem, cohorts, class}   class: 0 amplitude, 1 whole PLIC, 2 ten segments
models = { 'Amplitude only',      'M0_amplitude', {'intraop','postop'}, 0; ...
           'PAM, whole PLIC',     'one_PAM',      {'intraop','postop'}, 1; ...
           'Rotation',            'seg_angle',    {'postop'},           2; ...
           'Distance',            'seg_distance', {'intraop','postop'}, 2; ...
           'VTA',                 'seg_vta',      {'intraop','postop'}, 2; ...
           'Electric field',      'seg_field',    {'intraop','postop'}, 2; ...
           'PAM',                 'seg_PAM',      {'intraop','postop'}, 2 };
pwRef = find(strcmp(PW.models, 'seg_PAM'));

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 13], ...
             'Name', 'Fig X  Ablation (main)', 'NumberTitle', 'off');
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');
tl.OuterPosition = [0.01 0.06 0.99 0.94];

% metric columns: {name, ylabel, boot index, scale, bar base, number format, axis limits}
metrics = { 'AUC', 'AUC',     1, 1,   0.85, '%.3f', [0.85 1.05]; ...
            'COD', 'COD (%)', 2, 100, 0,    '%.1f', [-20 85] };
cohorts = {'postop', 'intraop'};
panelLetter = {'a', 'b'};
panelTitle = {'Postoperative cohort', 'Intraoperative cohort'};
fs = 8;

% sigMode: how pairwise significance (BCa 95% CI of the paired contrast excludes
% zero) is shown.  'star'     asterisk = differs from ten-segment PAM (default)
%                  'twosym'   asterisk as above, dagger = differs from the floor
%                             (amplitude only for AUC, whole-PLIC PAM for COD)
%                  'letters'  compact letter display: bars sharing a letter do
%                             not differ (insert-and-absorb, Piepho 2004)
%                  'brackets' one bracket per significant pair
%                  'matrix'   inset lower-triangular grid of all pairs
if ~exist('sigMode', 'var'), sigMode = 'star'; end
dagger = char(8224);

fprintf('\n%-20s %-9s %-5s %9s [%9s %9s]  vs ten-segment PAM\n', 'model', 'cohort', 'met', 'est', 'lo', 'hi');
axFirst = gobjects(1,2); panels = struct([]); np = 0;
for c = 1:2
    coh = cohorts{c}; cc = col.(coh);
    keep = cellfun(@(x) any(strcmp(x, coh)), models(:,3));
    mdl = models(keep, :); n = size(mdl, 1);
    for m = 1:2
        ax = nexttile(tl, (c-1)*2 + m); hold(ax, 'on');
        k = metrics{m,3}; sc = metrics{m,4}; base = metrics{m,5}; yl = metrics{m,7};
        est = nan(n,1); lo = est; hi = est;
        pwIdx = cellfun(@(x) find(strcmp(PW.models, x)), mdl(:,2));
        SIGM = PW.(coh).(metrics{m,1}).sig(pwIdx, pwIdx);
        valid = true(n,1);
        for i = 1:n
            if mdl{i,4} == 0 && k > 1, valid(i) = false; continue; end
            cell_ = matlab.lang.makeValidName(sprintf('%s_%s', mdl{i,2}, coh));
            b = boot.(cell_);
            est(i) = b.pt(k) * sc;
            [lo(i), hi(i)] = local_bca(b.bs(:,k) * sc, est(i), b.jk(:,k) * sc, 0.05);
        end
        SIGM(~valid, :) = false; SIGM(:, ~valid) = false;
        iPAM = find(strcmp(mdl(:,2), 'seg_PAM'));
        if k == 1, iFloor = find(strcmp(mdl(:,2), 'M0_amplitude')); else, iFloor = find(strcmp(mdl(:,2), 'one_PAM')); end
        vsPAM = SIGM(:, iPAM); vsFloor = SIGM(:, iFloor);
        for i = 1:n
            if ~valid(i), continue; end
            fprintf('%-20s %-9s %-5s %9.3f [%9.3f %9.3f]  %s\n', mdl{i,1}, coh, metrics{m,1}, est(i), lo(i), hi(i), repmat('*', 1, vsPAM(i)));
        end
        % compact letter display (re-lettered in bar order)
        letters = repmat({''}, n, 1);
        if strcmp(sigMode, 'letters')
            nd = ~SIGM; nd(1:n+1:end) = true; vi = find(valid);
            cols = {};
            for ii = 1:numel(vi), for jj = ii+1:numel(vi)
                i = vi(ii); j = vi(jj);
                if ~nd(i,j) || any(cellfun(@(q) all(ismember([i j], q)), cols)), continue; end
                placed = false;
                for q = 1:numel(cols)
                    if all(nd(i, cols{q})) && all(nd(j, cols{q})), cols{q} = unique([cols{q} i j]); placed = true; break; end
                end
                if ~placed, cols{end+1} = [i j]; end %#ok<SAGROW>
            end, end
            for i = vi', if ~any(cellfun(@(q) ismember(i, q), cols)), cols{end+1} = i; end, end %#ok<SAGROW>
            keepc = true(1, numel(cols));
            for q = 1:numel(cols), for r = 1:numel(cols)
                if q ~= r && keepc(r) && all(ismember(cols{q}, cols{r})) && numel(cols{q}) < numel(cols{r}), keepc(q) = false; end
            end, end
            cols = cols(keepc);
            [~, ord] = sort(cellfun(@min, cols)); cols = cols(ord);
            for q = 1:numel(cols), for i = cols{q}, letters{i} = [letters{i} char('a' + q - 1)]; end, end
        end
        % brackets: tier assignment for every significant pair
        br = [];
        if strcmp(sigMode, 'brackets')
            [pi_, pj_] = find(triu(SIGM, 1));
            span = pj_ - pi_; [~, ord] = sort(span); pi_ = pi_(ord); pj_ = pj_(ord);
            tiers = zeros(numel(pi_), 1);
            for q = 1:numel(pi_)
                t = 1;
                while any(tiers(1:q-1) == t & max(pi_(1:q-1), pi_(q)) <= min(pj_(1:q-1), pj_(q))), t = t + 1; end
                tiers(q) = t;
            end
            br = [pi_ pj_ tiers];
        end
        yr = diff(yl);
        if strcmp(sigMode, 'brackets') && ~isempty(br)
            top = max(hi(valid)) + 0.10*yr; step = 0.045*yr;
            yl(2) = max(yl(2), top + (max(br(:,3)) + 0.6) * step); yr = diff(yl);
        elseif strcmp(sigMode, 'matrix')
            yl(2) = yl(2) + 0.35*yr; yr = diff(yl);
        end
        for i = 1:n
            if ~valid(i), continue; end
            switch mdl{i,4}
                case 0, fc = colRef;
                case 1, fc = 0.45*cc + 0.55*[1 1 1];
                case 2, fc = cc;
            end
            patch(ax, i + [-0.36 0.36 0.36 -0.36], [base base est(i) est(i)], fc, 'EdgeColor', 'none');
            plot(ax, [i i], [lo(i) hi(i)], '-', 'Color', colCI, 'LineWidth', 0.8);
            plot(ax, i + [-0.12 0.12; -0.12 0.12]', [lo(i) lo(i); hi(i) hi(i)]', '-', 'Color', colCI, 'LineWidth', 0.8);
            lbl = sprintf(metrics{m,6}, est(i));
            switch sigMode
                case 'star',   if vsPAM(i), lbl = [lbl '*']; end %#ok<AGROW>
                case 'twosym', if vsPAM(i), lbl = [lbl '*']; end; if vsFloor(i), lbl = [lbl dagger]; end %#ok<AGROW>
            end
            text(ax, i, hi(i) + 0.02*yr, lbl, 'FontSize', fs - 1, 'Color', colTxt, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            if strcmp(sigMode, 'letters')
                text(ax, i, hi(i) + 0.075*yr, letters{i}, 'FontSize', fs, 'Color', colAxis, 'FontWeight', 'bold', ...
                     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            end
        end
        if strcmp(sigMode, 'brackets')
            for q = 1:size(br, 1)
                y = top + br(q,3) * step; i = br(q,1); j = br(q,2);
                plot(ax, [i i j j], [y - 0.012*yr, y, y, y - 0.012*yr], '-', 'Color', colAxis, 'LineWidth', 0.6);
            end
        end
        if k == 2
            i0 = find([mdl{:,4}] == 0);
            text(ax, i0, base + 0.03*yr, sprintf('not\ndefined'), 'FontSize', fs - 1, 'Color', colRef, ...
                 'FontAngle', 'italic', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        for i = 2:n
            if mdl{i,4} ~= mdl{i-1,4}
                xline(ax, i - 0.5, '-', 'Color', colSep, 'LineWidth', 0.5);
            end
        end
        yline(ax, base, '-', 'Color', colAxis, 'LineWidth', 0.6);
        xlim(ax, [0.4 n + 0.6]); ylim(ax, yl);
        set(ax, 'XTick', 1:n, 'XTickLabel', mdl(:,1), 'XTickLabelRotation', 40, 'Color', 'w', 'Box', 'off', ...
                'TickDir', 'out', 'FontSize', fs, 'Layer', 'top', 'TickLength', [0.015 0.015]);
        ax.XAxis.Color = colAxis; ax.YAxis.Color = colAxis; ax.XAxis.TickLength = [0 0];
        ylabel(ax, metrics{m,2}, 'FontSize', fs, 'Color', colAxis);
        if k == 1, set(ax, 'YTick', 0.85:0.05:1.0); else, set(ax, 'YTick', -20:20:80); end
        rows = find([mdl{:,4}] == 2);
        if ~any(strcmp(sigMode, {'brackets', 'matrix'}))
            text(ax, mean(rows), yl(2) - 0.02*yr, 'Ten PLIC segments', 'FontSize', fs - 1, 'Color', colAxis, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        end
        if m == 1
            axFirst(c) = ax;
            text(ax, 0, 1.06, panelTitle{c}, 'Units', 'normalized', 'FontSize', fs + 1, ...
                 'Color', cc, 'FontWeight', 'bold', 'Clipping', 'off');
        end
        np = np + 1; panels(np).ax = ax; panels(np).sig = SIGM; panels(np).valid = valid; panels(np).names = mdl(:,1);
    end
end

drawnow;
for c = 1:2
    p = axFirst(c).Position;
    annotation(fig, 'textbox', [max(p(1) - 0.075, 0), min(p(2) + p(4) - 0.005, 0.96), 0.03, 0.04], ...
        'String', panelLetter{c}, 'EdgeColor', 'none', 'FontSize', fs + 4, ...
        'FontWeight', 'bold', 'Color', colAxis);
end
if strcmp(sigMode, 'matrix')
    for q = 1:numel(panels)
        ax = panels(q).ax; p = ax.Position; v = find(panels(q).valid); nv = numel(v);
        ia = axes(fig, 'Position', [p(1) + 0.03*p(3), p(2) + 0.66*p(4), 0.34*p(3), 0.32*p(4)]); hold(ia, 'on');
        for r = 2:nv, for cc_ = 1:r-1
            fc = [1 1 1]; if panels(q).sig(v(r), v(cc_)), fc = colAxis; end
            patch(ia, cc_ + [0 1 1 0], -r + [0 0 1 1], fc, 'EdgeColor', colSep, 'LineWidth', 0.4);
        end, end
        abbr = cellfun(@(x) x(1), panels(q).names(v), 'UniformOutput', false);
        abbr(strcmp(panels(q).names(v), 'PAM, whole PLIC')) = {'W'};
        for r = 2:nv, text(ia, 0.85, -r + 0.5, abbr{r}, 'FontSize', fs - 2, 'HorizontalAlignment', 'right', 'Color', colTxt); end
        for cc_ = 1:nv-1, text(ia, cc_ + 0.5, -1 - 0.05, abbr{cc_}, 'FontSize', fs - 2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', colTxt); end
        axis(ia, 'equal', 'off'); xlim(ia, [0 nv]); ylim(ia, [-nv -1]);
    end
end
switch sigMode
    case 'star',     ln2 = '* differs from ten-segment PAM (paired contrast, 95% confidence interval excludes zero).';
    case 'twosym',   ln2 = ['* differs from ten-segment PAM; ' dagger ' differs from amplitude only (AUC) or whole-PLIC PAM (COD); paired contrasts, 95% CI excludes zero.'];
    case 'letters',  ln2 = 'Bars sharing a letter do not differ (paired contrast, 95% confidence interval includes zero).';
    case 'brackets', ln2 = 'Brackets connect pairs whose paired contrast has a 95% confidence interval excluding zero.';
    case 'matrix',   ln2 = 'Inset: filled cell = paired contrast with 95% confidence interval excluding zero (A amplitude, W whole-PLIC PAM, R rotation, D distance, V VTA, E electric field, P PAM).';
end
annotation(fig, 'textbox', [0.03 0.0 0.94 0.05], 'EdgeColor', 'none', 'FontSize', fs - 1, ...
    'Color', colTxt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'String', ...
    {'Bars: out-of-fold estimate; whiskers: 95% BCa confidence interval (hemisphere-cluster bootstrap). AUC axis truncated at 0.85.', ln2});

if batchStartupOptionUsed
    out = fullfile(repoRoot, 'fig_ablation_main_preview.png');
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
