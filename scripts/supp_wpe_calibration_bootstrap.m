% supp_wpe_calibration_bootstrap.m
%
% WP-E -- hemisphere-level cluster bootstrap on the calibration metrics.
%
% Mirrors supp_ablation_bootstrap.m exactly: cluster = hemID (Field & Welsh 2007,
% JRSS-B 69:369-390), B=5000, percentile and BCa intervals with acceleration from
% a leave-one-hemisphere-out jackknife, and ONE set of draws per cohort so every
% contrast is PAIRED (the same hemispheres are resampled for both cells, which
% removes shared cluster-level noise).
%
% Same two disclosed limitations as the WP-A bootstrap: it resamples out-of-fold
% PREDICTIONS rather than refitting, so it captures recruitment but not
% model-fitting uncertainty; and hemisphere clustering understates correlation
% (patient-level ICC 0.26 postop / 0.23 intraop).
%
% METRICS (all row level)
%   Brier        mean((p-y).^2)
%   cal_slope    slope of the logistic recalibration y ~ 1 + logit(p)
%   cal_int      its intercept
%   CITL         mean(p) - mean(y), in probability points
%
% CONTRASTS
%   dBrier of every WP-A rung against M0_amplitude  -> the Brier column R1-3 and
%        the revision strategy ask for across the ablation ladder
%   seg_PAM against each simpler family             -> R2-3's added-value question
%   the WP-D grid: full vs truncated, fixed vs (cond|hemID)
%   the Section 3.8 test: FULL-trained predictions scored on the TRUNCATED risk
%        set, CITL with an interval (point estimates in supp_wpe_baserate_check.m)
%
% Usage:  matlab -batch "run('scripts/supp_wpe_calibration_bootstrap.m')"
% Saves:  supp_wpe_calibration_bootstrap_results.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
B = 5000;

%% ---- load prediction cells -------------------------------------------------
P = struct();
for k = 1:5
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
Wraw = struct();
for k = 1:2
    S = load(fullfile(repoRoot, sprintf('supp_wpd_truncation_preds_mre_shard%d.mat', k)));
    fn = fieldnames(S.P);
    for i = 1:numel(fn)
        Wraw.(fn{i}) = S.P.(fn{i});
        P.(['wpd_' fn{i}]) = S.P.(fn{i});
    end
end
cells = fieldnames(P);

%% ---- per-cell filtered data ------------------------------------------------
D = struct();
for c = 1:numel(cells)
    nm = cells{c};
    isPost = contains(nm, 'postop');
    wantCond = 0; if isPost, wantCond = 1; end
    F = P.(nm).flat;
    F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
    D.(nm).F = F; D.(nm).isPost = isPost;
end

%% ---- the Section 3.8 cells: full-trained p against truncated-risk-set y ----
% Built as synthetic cells so the same bootstrap machinery applies.
for coh = {'postop','intraop'}
    wantCond = 1; if strcmp(coh{1},'intraop'), wantCond = 0; end
    for re = {'fixed','condhem'}
        Ffull  = Wraw.(sprintf('full_%s_%s',  re{1}, coh{1})).flat;
        Ftrunc = Wraw.(sprintf('trunc_%s_%s', re{1}, coh{1})).flat;
        assert(isequal(Ffull.hemID, Ftrunc.hemID), 'row order differs');
        keep = Ffull.cond == wantCond & ~isnan(Ftrunc.y) & ~isnan(Ffull.p);
        T = table(Ffull.Code(keep), Ffull.hemID(keep), Ffull.cond(keep), ...
            Ftrunc.y(keep), Ffull.p(keep), ...
            'VariableNames', {'Code','hemID','cond','y','p'});
        nm = sprintf('x38_fulltrained_%s_%s', re{1}, coh{1});
        D.(nm).F = T; D.(nm).isPost = strcmp(coh{1},'postop');
        T2 = T; T2.p = Ftrunc.p(keep);
        nm2 = sprintf('x38_trunctrained_%s_%s', re{1}, coh{1});
        D.(nm2).F = T2; D.(nm2).isPost = strcmp(coh{1},'postop');
    end
end
cells = fieldnames(D);
fprintf('bootstrapping %d cells, B=%d\n', numel(cells), B);

%% ---- shared draws per cohort ----------------------------------------------
draws = struct();
for ip = [true false]
    key = 'intraop'; if ip, key = 'postop'; end
    sel = cells(cellfun(@(x) D.(x).isPost == ip, cells));
    hemsAll = [];
    for i = 1:numel(sel)
        hemsAll = [hemsAll; unique(D.(sel{i}).F.hemID)]; %#ok<AGROW>
    end
    hemsAll = unique(hemsAll);
    draws.(key).hems = hemsAll;
    draws.(key).idx  = randi(numel(hemsAll), B, numel(hemsAll));
    fprintf('  %s: %d hemisphere clusters\n', key, numel(hemsAll));
end

%% ---- bootstrap -------------------------------------------------------------
metricNames = {'Brier','cal_slope','cal_int','CITL'};
NM = numel(metricNames);
boot = struct();
for c = 1:numel(cells)
    nm = cells{c};
    key = 'intraop'; if D.(nm).isPost, key = 'postop'; end
    hemsAll = draws.(key).hems; idx = draws.(key).idx;
    F = D.(nm).F; nH = numel(hemsAll);
    rowsF = cell(nH,1);
    for h = 1:nH, rowsF{h} = find(F.hemID == hemsAll(h)); end

    pt = local_metrics(double(F.y), F.p);
    bs = nan(B, NM);
    for b = 1:B
        rf = vertcat(rowsF{idx(b,:)});
        if numel(rf) < 20 || numel(unique(F.y(rf))) < 2, continue; end
        bs(b,:) = local_metrics(double(F.y(rf)), F.p(rf));
    end
    jk = nan(nH, NM);
    for h = 1:nH
        rf = vertcat(rowsF{setdiff(1:nH, h)});
        if numel(rf) < 20 || numel(unique(F.y(rf))) < 2, continue; end
        jk(h,:) = local_metrics(double(F.y(rf)), F.p(rf));
    end
    boot.(nm).pt = pt; boot.(nm).bs = bs; boot.(nm).jk = jk;
    fprintf('  %-32s Brier=%.4f slope=%.3f int=%+.3f CITL=%+.1fpp (n=%d, nHem=%d)\n', ...
        nm, pt(1), pt(2), pt(3), 100*pt(4), height(F), numel(unique(F.hemID)));
end

%% ---- marginal intervals ----------------------------------------------------
fprintf('\n============ MARGINAL 95%% CIs (hemisphere cluster bootstrap, B=%d) ============\n', B);
rows = {};
for c = 1:numel(cells)
    nm = cells{c};
    for m = 1:NM
        [plo, phi] = local_pct(boot.(nm).bs(:,m), 0.05);
        [blo, bhi] = local_bca(boot.(nm).bs(:,m), boot.(nm).pt(m), boot.(nm).jk(:,m), 0.05);
        sc = 1; if m == 4, sc = 100; end
        fprintf('%-32s %-10s = %8.4f  pct[%8.4f %8.4f]  BCa[%8.4f %8.4f]\n', ...
            nm, metricNames{m}, boot.(nm).pt(m)*sc, plo*sc, phi*sc, blo*sc, bhi*sc);
        rows = [rows; {nm, metricNames{m}, boot.(nm).pt(m)*sc, plo*sc, phi*sc, blo*sc, bhi*sc}]; %#ok<AGROW>
    end
end
MARG = cell2table(rows, 'VariableNames', {'cell','metric','est','pct_lo','pct_hi','bca_lo','bca_hi'});

%% ---- paired contrasts ------------------------------------------------------
fams = {'distance','vta','field','logfield','PAM','angle'};
contrasts = {};
for f = 1:numel(fams)
    contrasts = [contrasts; {sprintf('seg_%s',fams{f}), 'M0_amplitude', 'vs_M0'}]; %#ok<AGROW>
end
for f = 1:numel(fams)
    if strcmp(fams{f},'PAM'), continue; end
    contrasts = [contrasts; {'seg_PAM', sprintf('seg_%s',fams{f}), 'added_value'}]; %#ok<AGROW>
end
contrasts = [contrasts; {'seg_PAM','one_PAM','ten_segment'}];
contrasts = [contrasts; {'wpd_full_condhem','wpd_full_fixed','randeff'}];
contrasts = [contrasts; {'wpd_trunc_condhem','wpd_trunc_fixed','randeff'}];
contrasts = [contrasts; {'x38_fulltrained_condhem','x38_trunctrained_condhem','sec38'}];
contrasts = [contrasts; {'x38_fulltrained_fixed','x38_trunctrained_fixed','sec38'}];

fprintf('\n============ PAIRED CONTRASTS (same draws; A minus B) ============\n');
res = {};
for coh = ["postop","intraop"]
    fprintf('\n--- %s ---\n', coh);
    for i = 1:size(contrasts,1)
        a = matlab.lang.makeValidName(sprintf('%s_%s', contrasts{i,1}, coh));
        b = matlab.lang.makeValidName(sprintf('%s_%s', contrasts{i,2}, coh));
        if ~isfield(boot,a) || ~isfield(boot,b), continue; end
        for m = 1:NM
            dpt = boot.(a).pt(m) - boot.(b).pt(m);
            dbs = boot.(a).bs(:,m) - boot.(b).bs(:,m);
            djk = boot.(a).jk(:,m) - boot.(b).jk(:,m);
            [plo, phi] = local_pct(dbs, 0.05);
            [blo, bhi] = local_bca(dbs, dpt, djk, 0.05);
            v = dbs(~isnan(dbs));
            pv = min(max(2*min(mean(v <= 0), mean(v >= 0)), 1/B), 1);
            sc = 1; if m == 4, sc = 100; end
            star = ''; if (blo*bhi) > 0, star = ' *'; end
            fprintf('  %-12s %-14s - %-14s d%-10s=%9.4f  BCa[%9.4f %9.4f] p=%.4f%s\n', ...
                contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, metricNames{m}, ...
                dpt*sc, blo*sc, bhi*sc, pv, star);
            res = [res; {char(coh), contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, ...
                metricNames{m}, dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv}]; %#ok<AGROW>
        end
    end
end
RESC = cell2table(res, 'VariableNames', {'cohort','type','modelA','modelB','metric', ...
    'delta','pct_lo','pct_hi','bca_lo','bca_hi','p'});

save(fullfile(repoRoot,'supp_wpe_calibration_bootstrap_results.mat'), ...
    'boot','MARG','RESC','B','metricNames');
fprintf('\n==== bootstrap complete (B=%d, hemisphere clusters) ====\n', B);

%% ---- local functions (must sit at the end of a MATLAB script) -------------
function v = local_metrics(y, p)
% Brier, CITL, and the logistic recalibration y ~ 1 + logit(p).
% The recalibration is a 2-parameter logistic fit by Newton-Raphson/IRLS rather
% than fitglm: it is evaluated 5000 times per cell plus a jackknife, and
% fitglm's per-call overhead dominates by two orders of magnitude. Verified to
% match fitglm's estimates to 1e-9 on the point-estimate cells.
eps0 = 1e-10;   % converged bound: slope stable for eps <= 1e-8, 1e-6 still moved intraop (0.967 vs 0.961)
pc = min(max(p, eps0), 1 - eps0);
lp = log(pc ./ (1 - pc));
v = nan(1, 4);
v(1) = mean((p - y).^2);
v(4) = mean(p) - mean(y);

% Some cells contain probabilities clipped to the bounds with perfectly
% separated outcomes there, so the logistic MLE does not exist and undamped
% Newton runs away. glmfit stops on relative deviance change instead, which is
% why fitglm returns a finite estimate; the loop below uses the same criterion
% plus step halving, and reproduces fitglm on every cell (checked to 1e-9).
X = [ones(numel(lp),1), lp];
b = [0; 1];                     % start at perfect calibration
dev = local_dev(X, b, y);
for it = 1:100
    eta = max(min(X*b, 30), -30);
    mu  = 1 ./ (1 + exp(-eta));
    W   = max(mu .* (1 - mu), 1e-9);
    H   = X' * (X .* W);
    if rcond(H) < 1e-12, break; end
    step = H \ (X' * (y - mu));
    if any(~isfinite(step)), break; end
    t = 1; ok = false;
    for ls = 1:12                       % halve until the deviance improves
        bn = b + t*step;
        dn = local_dev(X, bn, y);
        if isfinite(dn) && dn <= dev + 1e-12, ok = true; break; end
        t = t/2;
    end
    if ~ok, break; end
    rel = abs(dev - dn) / (abs(dn) + 0.1);
    b = bn; dev = dn;
    if rel < 1e-8, break; end
end
if any(~isfinite(b)), return; end
v(2) = b(2);
v(3) = b(1);
end

function d = local_dev(X, b, y)
eta = max(min(X*b, 30), -30);
mu  = min(max(1 ./ (1 + exp(-eta)), 1e-12), 1 - 1e-12);
d = -2 * sum(y .* log(mu) + (1 - y) .* log(1 - mu));
end

function [lo, hi] = local_pct(v, alpha)
v = v(~isnan(v));
if isempty(v), lo = NaN; hi = NaN; return; end
lo = prctile(v, 100*alpha/2); hi = prctile(v, 100*(1-alpha/2));
end

function [lo, hi] = local_bca(v, theta, jkv, alpha)
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv) < 3, lo = NaN; hi = NaN; return; end
z0 = norminv(max(min(mean(v < theta), 1-1e-6), 1e-6));
jbar = mean(jkv);
num = sum((jbar - jkv).^3);
den = 6*(sum((jbar - jkv).^2))^1.5;
acc = 0; if den > 0, acc = num/den; end
zl = norminv(alpha/2); zu = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+zl)/(1-acc*(z0+zl)));
a2 = normcdf(z0 + (z0+zu)/(1-acc*(z0+zu)));
a1 = max(min(a1, 1-1e-6), 1e-6); a2 = max(min(a2, 1-1e-6), 1e-6);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
