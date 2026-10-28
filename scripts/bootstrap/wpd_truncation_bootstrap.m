% wpd_truncation_bootstrap.m
%
% WP-D (R1-2) — hemisphere-level cluster bootstrap on the outcome-construction
% sensitivity analysis captured by wpd_truncation_capture.m. R1-2 asks for
% the restricted-to-observed-responses sensitivity analysis "with patient-level
% confidence intervals"; this produces them.
%
% Same design as ablation_bootstrap.m, deliberately — identical clustering,
% B, and interval machinery, so the WP-D intervals are directly comparable to
% the WP-A ablation intervals:
%  - Cluster = hemisphere (hemID), resampled with replacement.
%  - Resamples PREDICTIONS, not refits. Each prediction is already out-of-sample
%    (LOOCV leaves the patient out), so this captures recruitment uncertainty but
%    NOT model-fitting uncertainty. Disclose in Methods.
%  - PAIRED contrasts: cells within a cohort are scored on the SAME draw, so a
%    difference removes shared cluster-level noise. Marginal intervals are also
%    reported, but overlap of two marginal intervals is not a test of their
%    difference.
%  - Intervals: percentile and BCa (acceleration from a leave-one-hemisphere-out
%    jackknife). BCa preferred for COD, a ratio statistic and plausibly skewed.
%
% CONTRASTS REPORTED
%   construction  full - trunc, within each random-effects level
%                 -> "what does truncation cost?", the R1-2 answer
%   randomeffects condhem - fixed, within each truncation level
%                 -> does (cond|hemID) help the truncated construction too?
%
% READING THE AUC CONTRAST. COD and MAE are exactly paired: the trajectory-level
% target is the continuous observed threshold (overview.ClinAny <- ClinDouble),
% which truncation never touches, so identical trajectories with identical
% targets are scored in both constructions. AUC is different: truncation
% censors untested suprathreshold rows to NaN, so each construction's AUC is
% computed over its own risk set. A construction contrast on AUC therefore
% measures "discrimination over the rows this construction treats as observed",
% not a like-for-like difference on fixed data. That is the whole substance of
% R2-4's concern, so the number is the right one to report -- but it must be
% described as a change of estimand, not as the model getting worse. The
% random-effects contrasts have no such caveat: risk sets are identical within
% a truncation level.
%
% Usage: matlab -batch "run('scripts/wpd_truncation_bootstrap.m')"

clearvars -except SUFFIX; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
% SUFFIX selects the capture basis. '_mre' (default, CANONICAL): captures made
% with settings.marginalizeRE = true (supp_wpd_truncation_preds_mre_shard*.mat,
% 8 Oct). '' : the legacy 6 Oct captures at a random-effects vector of zero,
% kept only for reproducing the pre-correction numbers. COD/MAE/ranking are
% identical on both; only the (cond|hemID) cells' row-level AUC differs.
if ~exist('SUFFIX','var'), SUFFIX = '_mre'; end
fprintf('capture basis: ''%s''\n', SUFFIX);
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
B = 5000;

%% Load captured predictions
P = struct();
for k = 0:2
    f = fullfile(ckDir, sprintf('supp_wpd_truncation_preds%s_shard%d.mat', SUFFIX, k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn)
        if isfield(S.P.(fn{i}), 'error'), continue; end   % skip failed cells
        P.(fn{i}) = S.P.(fn{i});
    end
    fprintf('loaded shard %d (%d cells)\n', k, numel(fn));
end
cells = fieldnames(P);
assert(~isempty(cells), 'no captured cells found -- run wpd_truncation_capture.m first');
fprintf('total %d cells: %s\n', numel(cells), strjoin(cells', ', '));

%% Per-cell data, filtered to that cell's own test cohort
% raw cond: 1 = postop, 0 = intraop
%
% POSITIONAL KEYS. Every cell is built from the same loadpamdata row order:
% within a shard dBase/ovBase are reused unchanged, and across shards the two
% loads differ only by the elementwise truncation transform on one column
% (ClinAny), so row count and row order are identical. run_looAnalysis writes
% yhat into the existing tables by logical index and never reorders or subsets
% them. Row position is therefore a valid join key across all eight cells --
% and the only valid one: hemID+Contact is NOT unique for intraop, because
% loadpamdata drops Depth and renames Label->Contact (the known intraop join
% hazard). Keys are assigned BEFORE any NaN filtering.
D = struct();
nTrajRaw = []; nFlatRaw = [];
for c = 1:numel(cells)
    nm = cells{c};
    isPost = endsWith(nm, 'postop');
    wantCond = 0; if isPost, wantCond = 1; end
    T = P.(nm).traj; F = P.(nm).flat;
    nTrajRaw(end+1) = height(T); nFlatRaw(end+1) = height(F); %#ok<SAGROW>
    T.key = (1:height(T))';
    F.key = (1:height(F))';
    T = T(T.cond == wantCond & ~isnan(T.obs) & ~isnan(T.pred), :);
    F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
    D.(nm).T = T; D.(nm).F = F; D.(nm).isPost = isPost;
end
assert(numel(unique(nTrajRaw)) == 1 && numel(unique(nFlatRaw)) == 1, ...
    'cells have different raw table heights (%s traj / %s flat) -- positional keys invalid', ...
    mat2str(unique(nTrajRaw)), mat2str(unique(nFlatRaw)));
fprintf('positional keys valid: all cells %d trajectory rows, %d flat rows\n', ...
    nTrajRaw(1), nFlatRaw(1));

%% Pairing check -- measured, not asserted
% Truncation can cost a trajectory its predicted threshold: if the truncated
% model's predicted probability never crosses 0.5 within 0.5-7 mA, that
% trajectory yields no threshold and drops out of COD/MAE. Postop loses none;
% intraop does, so the construction contrast is NOT automatically like-for-like
% there. Both versions are reported below (own-set and common-set).
fprintf('\n---- pairing check ----\n');
for re = ["fixed","condhem"]
    for coh = ["postop","intraop"]
        a = char("full_"  + re + "_" + coh);
        b = char("trunc_" + re + "_" + coh);
        if ~isfield(D,a) || ~isfield(D,b), continue; end
        [common, ia, ib] = intersect(D.(a).T.key, D.(b).T.key);
        obsMax = NaN;
        if ~isempty(common)
            obsMax = max(abs(D.(a).T.obs(ia) - D.(b).T.obs(ib)));
        end
        fprintf('%-8s %-8s traj: full %d, trunc %d, common %d, max|obs diff| on common = %g\n', ...
            re, coh, height(D.(a).T), height(D.(b).T), numel(common), obsMax);
        assert(isnan(obsMax) || obsMax < 1e-9, ...
            'observed thresholds differ across constructions -- truncation touched the target');
        fprintf('%-8s %-8s flat: full %d, trunc %d, common %d (truncated rows are the tested ones)\n', ...
            re, coh, height(D.(a).F), height(D.(b).F), ...
            numel(intersect(D.(a).F.key, D.(b).F.key)));
    end
end

%% Shared draws per cohort, so every contrast within a cohort is paired
draws = struct();
for ip = [true false]
    key = 'intraop'; if ip, key = 'postop'; end
    sel = cells(cellfun(@(x) D.(x).isPost == ip, cells));
    if isempty(sel), continue; end
    hemsAll = [];
    for i = 1:numel(sel)
        hemsAll = [hemsAll; unique(D.(sel{i}).T.hemID)]; %#ok<AGROW>
    end
    hemsAll = unique(hemsAll);
    nH = numel(hemsAll);
    draws.(key).hems = hemsAll;
    draws.(key).idx  = randi(nH, B, nH);
    fprintf('\n%s: %d hemisphere clusters\n', key, nH);
end

%% Bootstrap each cell
metricNames = {'AUC','COD','MAE'};
boot = struct();
fprintf('\n---- point estimates ----\n');
for c = 1:numel(cells)
    nm = cells{c};
    key = 'intraop'; if D.(nm).isPost, key = 'postop'; end
    hemsAll = draws.(key).hems; idx = draws.(key).idx;
    T = D.(nm).T; F = D.(nm).F;
    nH = numel(hemsAll);
    rowsT = cell(nH,1); rowsF = cell(nH,1);
    for h = 1:nH
        rowsT{h} = find(T.hemID == hemsAll(h));
        rowsF{h} = find(F.hemID == hemsAll(h));
    end
    pt = [local_auc(F.y, F.p), getCoD(T.pred, T.obs), mean(abs(T.pred - T.obs))];
    bs = nan(B, 3);
    for b = 1:B
        sel = idx(b,:);
        rt = vertcat(rowsT{sel}); rf = vertcat(rowsF{sel});
        if numel(rt) < 10 || numel(unique(F.y(rf))) < 2, continue; end
        bs(b,1) = local_auc(F.y(rf), F.p(rf));
        bs(b,2) = getCoD(T.pred(rt), T.obs(rt));
        bs(b,3) = mean(abs(T.pred(rt) - T.obs(rt)));
    end
    jk = nan(nH, 3);
    for h = 1:nH
        sel = setdiff(1:nH, h);
        rt = vertcat(rowsT{sel}); rf = vertcat(rowsF{sel});
        if numel(rt) < 10 || numel(unique(F.y(rf))) < 2, continue; end
        jk(h,1) = local_auc(F.y(rf), F.p(rf));
        jk(h,2) = getCoD(T.pred(rt), T.obs(rt));
        jk(h,3) = mean(abs(T.pred(rt) - T.obs(rt)));
    end
    boot.(nm).pt = pt; boot.(nm).bs = bs; boot.(nm).jk = jk;
    fprintf('  %-26s AUC=%.3f COD=%6.2f%% MAE=%.3f  (nTraj=%d, nFlat=%d, nHem=%d)\n', ...
        nm, pt(1), pt(2)*100, pt(3), height(T), height(F), numel(unique(T.hemID)));
end

%% Marginal intervals
fprintf('\n============ MARGINAL 95%% CIs (hemisphere cluster bootstrap, B=%d) ============\n', B);
MARG = {};
for c = 1:numel(cells)
    nm = cells{c};
    for m = 1:3
        [plo, phi] = local_pct(boot.(nm).bs(:,m), 0.05);
        [blo, bhi] = local_bca(boot.(nm).bs(:,m), boot.(nm).pt(m), boot.(nm).jk(:,m), 0.05);
        sc = 1; if m == 2, sc = 100; end
        fprintf('%-26s %-4s = %7.3f  pct[%7.3f %7.3f]  BCa[%7.3f %7.3f]\n', ...
            nm, metricNames{m}, boot.(nm).pt(m)*sc, plo*sc, phi*sc, blo*sc, bhi*sc);
        MARG = [MARG; {nm, metricNames{m}, boot.(nm).pt(m)*sc, ...
            plo*sc, phi*sc, blo*sc, bhi*sc}]; %#ok<AGROW>
    end
end

%% Paired contrasts
contrasts = {};
for re = ["fixed","condhem"]
    contrasts = [contrasts; {char("full_"+re), char("trunc_"+re), 'construction'}]; %#ok<AGROW>
end
for tr = ["full","trunc"]
    contrasts = [contrasts; {char(tr+"_condhem"), char(tr+"_fixed"), 'randomeffects'}]; %#ok<AGROW>
end

fprintf('\n============ PAIRED CONTRASTS (same draws; A minus B) ============\n');
res = {};
for coh = ["postop","intraop"]
    fprintf('\n--- %s ---\n', coh);
    for i = 1:size(contrasts,1)
        a = char(string(contrasts{i,1}) + "_" + coh);
        b = char(string(contrasts{i,2}) + "_" + coh);
        if ~isfield(boot,a) || ~isfield(boot,b), continue; end
        for m = 1:3
            dpt = boot.(a).pt(m) - boot.(b).pt(m);
            dbs = boot.(a).bs(:,m) - boot.(b).bs(:,m);
            djk = boot.(a).jk(:,m) - boot.(b).jk(:,m);
            [plo, phi] = local_pct(dbs, 0.05);
            [blo, bhi] = local_bca(dbs, dpt, djk, 0.05);
            v = dbs(~isnan(dbs));
            pv = 2*min(mean(v <= 0), mean(v >= 0));
            pv = min(max(pv, 1/B), 1);
            sc = 1; if m == 2, sc = 100; end
            star = ''; if (blo*bhi) > 0, star = ' *'; end
            fprintf('  %-14s %-14s - %-14s d%-4s=%8.3f  pct[%8.3f %8.3f] BCa[%8.3f %8.3f] p=%.4f%s\n', ...
                contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, metricNames{m}, ...
                dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv, star);
            res = [res; {char(coh), contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, ...
                   metricNames{m}, dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv}]; %#ok<AGROW>
        end
    end
end

%% Strictly like-for-like contrasts, on rows/trajectories both cells scored
% The contrasts above let each cell use everything it predicted. For the
% construction contrast that mixes two effects: the model's predictions got
% worse, AND truncation changed which rows and trajectories are scoreable.
% This pass removes the second effect by restricting both cells to their
% intersection, which is the comparison R1-2 is actually asking for:
%   - COD/MAE on the trajectories both constructions produced a threshold for
%   - AUC on the rows truncation treats as observed, i.e. the amplitudes that
%     were genuinely tested -- both models scored on exactly the same tested
%     rows, which is the one AUC comparison with no estimand change at all.
fprintf('\n============ LIKE-FOR-LIKE CONTRASTS (common rows/trajectories) ============\n');
res2 = {};
for coh = ["postop","intraop"]
    fprintf('\n--- %s ---\n', coh);
    for i = 1:size(contrasts,1)
        a = char(string(contrasts{i,1}) + "_" + coh);
        b = char(string(contrasts{i,2}) + "_" + coh);
        if ~isfield(D,a) || ~isfield(D,b), continue; end
        key = 'intraop'; if D.(a).isPost, key = 'postop'; end
        hemsAll = draws.(key).hems; idx = draws.(key).idx; nH = numel(hemsAll);

        [~, iaT, ibT] = intersect(D.(a).T.key, D.(b).T.key);
        [~, iaF, ibF] = intersect(D.(a).F.key, D.(b).F.key);
        Ta = D.(a).T(iaT,:); Tb = D.(b).T(ibT,:);
        Fa = D.(a).F(iaF,:); Fb = D.(b).F(ibF,:);
        assert(isequal(Ta.key, Tb.key) && isequal(Fa.key, Fb.key), 'alignment failed');

        rowsT = cell(nH,1); rowsF = cell(nH,1);
        for h = 1:nH
            rowsT{h} = find(Ta.hemID == hemsAll(h));
            rowsF{h} = find(Fa.hemID == hemsAll(h));
        end
        ptA = [local_auc(Fa.y, Fa.p), getCoD(Ta.pred, Ta.obs), mean(abs(Ta.pred - Ta.obs))];
        ptB = [local_auc(Fb.y, Fb.p), getCoD(Tb.pred, Tb.obs), mean(abs(Tb.pred - Tb.obs))];
        dbs = nan(B,3); djk = nan(nH,3);
        for b2 = 1:B
            sel = idx(b2,:);
            rt = vertcat(rowsT{sel}); rf = vertcat(rowsF{sel});
            if numel(rt) < 10 || numel(unique(Fa.y(rf))) < 2, continue; end
            dbs(b2,1) = local_auc(Fa.y(rf), Fa.p(rf)) - local_auc(Fb.y(rf), Fb.p(rf));
            dbs(b2,2) = getCoD(Ta.pred(rt), Ta.obs(rt)) - getCoD(Tb.pred(rt), Tb.obs(rt));
            dbs(b2,3) = mean(abs(Ta.pred(rt) - Ta.obs(rt))) - mean(abs(Tb.pred(rt) - Tb.obs(rt)));
        end
        for h = 1:nH
            sel = setdiff(1:nH, h);
            rt = vertcat(rowsT{sel}); rf = vertcat(rowsF{sel});
            if numel(rt) < 10 || numel(unique(Fa.y(rf))) < 2, continue; end
            djk(h,1) = local_auc(Fa.y(rf), Fa.p(rf)) - local_auc(Fb.y(rf), Fb.p(rf));
            djk(h,2) = getCoD(Ta.pred(rt), Ta.obs(rt)) - getCoD(Tb.pred(rt), Tb.obs(rt));
            djk(h,3) = mean(abs(Ta.pred(rt) - Ta.obs(rt))) - mean(abs(Tb.pred(rt) - Tb.obs(rt)));
        end
        for m = 1:3
            dpt = ptA(m) - ptB(m);
            [plo, phi] = local_pct(dbs(:,m), 0.05);
            [blo, bhi] = local_bca(dbs(:,m), dpt, djk(:,m), 0.05);
            v = dbs(~isnan(dbs(:,m)),m);
            pv = min(max(2*min(mean(v <= 0), mean(v >= 0)), 1/B), 1);
            sc = 1; if m == 2, sc = 100; end
            star = ''; if (blo*bhi) > 0, star = ' *'; end
            fprintf('  %-14s %-14s - %-14s d%-4s=%8.3f  pct[%8.3f %8.3f] BCa[%8.3f %8.3f] p=%.4f%s\n', ...
                contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, metricNames{m}, ...
                dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv, star);
            res2 = [res2; {char(coh), contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, ...
                metricNames{m}, ptA(m)*sc, ptB(m)*sc, dpt*sc, plo*sc, phi*sc, ...
                blo*sc, bhi*sc, pv, height(Ta), height(Fa)}]; %#ok<AGROW>
        end
    end
end

%% Ranking accuracy (postop only) — captured with its own hemID bootstrap
fprintf('\n============ RANKING ACCURACY, postop (topBottomAccuracy_new, B=5000, 95%% CI) ============\n');
RANK = {};
for c = 1:numel(cells)
    nm = cells{c};
    if ~isfield(P.(nm), 'rank'), continue; end
    R = P.(nm).rank;
    for cm = ["dir_level","dir","level","all"]
        for md = ["bottom","top"]
            row = R(R.contactMode == cm & R.mode == md, :);
            if isempty(row), continue; end
            fprintf('%-26s %-10s %-7s %5.1f%% [%5.1f %5.1f]  chance %5.1f%%  p=%.4f\n', ...
                nm, cm, md, row.acc_pct, row.acc_ci_lo, row.acc_ci_hi, ...
                row.chance_pct, row.pval);
            RANK = [RANK; {nm, char(cm), char(md), row.acc_pct, row.acc_ci_lo, ...
                row.acc_ci_hi, row.chance_pct, row.pval}]; %#ok<AGROW>
        end
    end
end

%% Save
RES  = cell2table(res, 'VariableNames', {'cohort','type','modelA','modelB','metric', ...
    'delta','pct_lo','pct_hi','bca_lo','bca_hi','p'});
RES2 = cell2table(res2, 'VariableNames', {'cohort','type','modelA','modelB','metric', ...
    'estA','estB','delta','pct_lo','pct_hi','bca_lo','bca_hi','p','nTraj','nFlat'});
MARGT = cell2table(MARG, 'VariableNames', {'cell','metric','est', ...
    'pct_lo','pct_hi','bca_lo','bca_hi'});
if ~isempty(RANK)
    RANKT = cell2table(RANK, 'VariableNames', {'cell','contactMode','mode', ...
        'acc_pct','ci_lo','ci_hi','chance_pct','p'});
else
    RANKT = table();
end
save(fullfile(ckDir,['supp_wpd_truncation_bootstrap_results' SUFFIX '.mat']), ...
    'boot', 'RES', 'RES2', 'MARGT', 'RANKT', 'B');
fprintf('\n==== WP-D bootstrap complete (B=%d, hemisphere clusters) ====\n', B);

%% ---- local functions ----
function a = local_auc(y, p)
% Mann-Whitney form of the AUC; far faster than perfcurve inside a 5000x loop.
np = sum(y == 1); nn = sum(y == 0);
if np == 0 || nn == 0, a = NaN; return; end
r = tiedrank(p);
a = (sum(r(y == 1)) - np*(np+1)/2) / (np*nn);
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
acc = 0; if den ~= 0, acc = num/den; end
za = norminv(alpha/2); zb = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+za)/(1 - acc*(z0+za)));
a2 = normcdf(z0 + (z0+zb)/(1 - acc*(z0+zb)));
a1 = max(min(a1, 0.999), 0.001); a2 = max(min(a2, 0.999), 0.001);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
