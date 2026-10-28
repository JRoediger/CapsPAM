% ablation_bootstrap.m
%
% Hemisphere-level cluster bootstrap (Field & Welsh 2007, JRSS-B 69:369-390)
% on the saved out-of-fold predictions of every variant-B ablation cell.
%
% DESIGN
%  - Cluster = hemisphere (hemID), resampled with replacement, per user
%    decision. For the methods: the variance decomposition gives a
%    patient-level ICC of 0.26 (postop) / 0.23 (intraop), and hemisphere
%    contributes only 2% of intraop threshold variance, so intraop intervals
%    are narrower than the data strictly supports.
%  - Resamples PREDICTIONS, not refits. Each prediction is already
%    out-of-sample (LOOCV leaves the patient out), so this captures
%    recruitment uncertainty but NOT model-fitting uncertainty. Disclose.
%  - PAIRED contrasts: every cell is scored on the SAME draw, so a difference
%    removes shared cluster-level noise. Marginal intervals are reported too
%    (R1-3 asks for them) but overlap of two marginal intervals is NOT a test
%    of their difference.
%  - Intervals: percentile and BCa (bias-corrected and accelerated;
%    acceleration from a leave-one-hemisphere-out jackknife). BCa is preferred
%    for COD, a ratio statistic and so plausibly skewed.
%
% Metrics: AUC (row level, Mann-Whitney form for speed), COD, MAE.
% Ranking CIs are not recomputed here -- topBottomAccuracy_new already runs a
% 5000-iteration bootstrap resampling hemID groups, i.e. the same clustering.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
B = 5000;

P = struct();
% Shard 6 holds the re-capture of seg_logfield_intraop (see the shard-6 note
% in ablation_capture_preds.m). Later shards overwrite earlier ones on
% name collision, which is safe: every cell is deterministic under rng(42).
for k = 1:6
    f = fullfile(ckDir, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
cells = fieldnames(P);
fprintf('loaded %d captured cells\n', numel(cells));

%% Per-cell data, filtered to that cell's own test cohort.
% raw cond: 1 = postop, 0 = intraop
D = struct();
for c = 1:numel(cells)
    nm = cells{c};
    isPost = contains(nm, 'postop');
    wantCond = 0; if isPost, wantCond = 1; end
    T = P.(nm).traj; F = P.(nm).flat;
    T = T(T.cond == wantCond & ~isnan(T.obs) & ~isnan(T.pred), :);
    F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
    D.(nm).T = T; D.(nm).F = F; D.(nm).isPost = isPost;
end

%% Shared draws per cohort, so all contrasts are paired.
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
    fprintf('%s: %d hemisphere clusters\n', key, nH);
end

metricNames = {'AUC','COD','MAE'};
boot = struct();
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
    fprintf('  %-28s AUC=%.3f COD=%6.2f%% MAE=%.3f  (nTraj=%d, nHem=%d)\n', ...
        nm, pt(1), pt(2)*100, pt(3), height(T), numel(unique(T.hemID)));
end

fprintf('\n============ MARGINAL 95%% CIs (hemisphere cluster bootstrap, B=%d) ============\n', B);
for c = 1:numel(cells)
    nm = cells{c};
    for m = 1:3
        if m > 1 && contains(nm, 'M0'), continue; end   % M0: AUC only, COD/MAE undefined
        [plo, phi] = local_pct(boot.(nm).bs(:,m), 0.05);
        [blo, bhi] = local_bca(boot.(nm).bs(:,m), boot.(nm).pt(m), boot.(nm).jk(:,m), 0.05);
        sc = 1; if m == 2, sc = 100; end
        fprintf('%-28s %-4s = %7.3f  pct[%7.3f %7.3f]  BCa[%7.3f %7.3f]\n', ...
            nm, metricNames{m}, boot.(nm).pt(m)*sc, plo*sc, phi*sc, blo*sc, bhi*sc);
    end
end

%% Paired contrasts that carry the argument.
fams = {'distance','vta','field','logfield','PAM'};
contrasts = {};
for f = 1:numel(fams)
    contrasts = [contrasts; {sprintf('seg_%s',fams{f}), sprintf('one_%s',fams{f}), 'gradient'}]; %#ok<AGROW>
end
for f = 1:numel(fams)
    if strcmp(fams{f},'PAM'), continue; end
    contrasts = [contrasts; {'seg_PAM', sprintf('seg_%s',fams{f}), 'incremental'}]; %#ok<AGROW>
end
% floor: EVERY model against amplitude-only, not just PAM. The manuscript
% states that whole-PLIC descriptors exceed the amplitude floor only
% marginally while every segmented model exceeds it clearly; both claims
% need their own paired contrast. AUC only -- M0 assigns one threshold per
% electrode so it has no COD/MAE, which the metric loop below enforces by
% skipping m>1 whenever either side is M0.
for f = 1:numel(fams)
    contrasts = [contrasts; {sprintf('seg_%s',fams{f}), 'M0_amplitude', 'floor'}]; %#ok<AGROW>
    contrasts = [contrasts; {sprintf('one_%s',fams{f}), 'M0_amplitude', 'floor'}]; %#ok<AGROW>
end
contrasts = [contrasts; {'seg_angle','M0_amplitude','floor'}];
% angle rung (R2-3 names orientation explicitly)
contrasts = [contrasts; {'seg_PAM','seg_angle','incremental'}];
% heterogeneous (SPM, primary) minus homogeneous, within each family
for f = 1:numel(fams)
    switch fams{f}
        case 'PAM',      contrasts = [contrasts; {'seg_PAM','seg_PAMhomog','tissue'}]; %#ok<AGROW>
        case 'vta',      contrasts = [contrasts; {'seg_vta','seg_vtahomog','tissue'}]; %#ok<AGROW>
        case 'field',    contrasts = [contrasts; {'seg_field','seg_fieldhomog','tissue'}]; %#ok<AGROW>
        case 'logfield', contrasts = [contrasts; {'seg_logfield','seg_logfieldhomog','tissue'}]; %#ok<AGROW>
    end
end

fprintf('\n============ PAIRED CONTRASTS (same draws; A minus B) ============\n');
res = {};
for coh = ["postop","intraop"]
    fprintf('\n--- %s ---\n', coh);
    for i = 1:size(contrasts,1)
        a = matlab.lang.makeValidName(sprintf('%s_%s', contrasts{i,1}, coh));
        b = matlab.lang.makeValidName(sprintf('%s_%s', contrasts{i,2}, coh));
        if ~isfield(boot,a) || ~isfield(boot,b), continue; end
        for m = 1:3
            if m > 1 && (contains(a,'M0') || contains(b,'M0')), continue; end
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
            fprintf('  %-12s %-13s - %-13s d%-4s=%8.3f  pct[%8.3f %8.3f] BCa[%8.3f %8.3f] p=%.4f%s\n', ...
                contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, metricNames{m}, ...
                dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv, star);
            res = [res; {char(coh), contrasts{i,3}, contrasts{i,1}, contrasts{i,2}, ...
                   metricNames{m}, dpt*sc, plo*sc, phi*sc, blo*sc, bhi*sc, pv}]; %#ok<AGROW>
        end
    end
end
RES = cell2table(res, 'VariableNames', {'cohort','type','modelA','modelB','metric', ...
    'delta','pct_lo','pct_hi','bca_lo','bca_hi','p'});
save(fullfile(ckDir,'supp_ablation_bootstrap_results_mre.mat'), 'boot', 'RES', 'B');
fprintf('\n==== bootstrap complete (B=%d, hemisphere clusters) ====\n', B);

%% ---- local functions (must sit at the end of a MATLAB script) ----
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
