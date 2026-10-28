% supp_wpe_patient_level_sensitivity.m
%
% WP-E / WP-B -- how much do the confidence intervals widen if the bootstrap
% clusters on PATIENT rather than on hemisphere?
%
% WHY. R1-4 asks for "cluster-robust inference, mixed-effects modeling, or
% patient-level bootstrap"; R2-4 asks for clustering "at the patient or
% stimulation-site level". The analysis clusters on hemisphere. Postoperatively
% that is 22 hemispheres from 11 patients -- exactly two per patient -- so
% hemisphere clustering treats as independent two electrodes that share a
% patient, a surgery and an anatomy. R2-8 objects to the contact-level results
% resting on "only 22 leads from 11 patients", which is the same point.
%
% The existing design is therefore anti-conservative relative to what the
% reviewers asked for, and supp_ablation_bootstrap.m's own header says so
% (patient ICC 0.26 postop / 0.23 intraop). This script quantifies the gap so
% the response can report it rather than be asked for it.
%
% Metrics: the four R1-3 names -- AUC, COD (explained variance), MAE -- plus
% Brier. Ranking accuracy is NOT covered: topBottomAccuracy_new resamples
% hemID groups internally, so patient-level ranking intervals need a change in
% that function, not here.
%
% Basis: supp_ablation_preds_mre_shard*.mat (marginalizeRE = true), the
% canonical capture. Primary PAM model, both cohorts.
%
% Usage:  matlab -batch "run('scripts/supp_wpe_patient_level_sensitivity.m')"
% Saves:  supp_wpe_patient_level_sensitivity.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
B = 5000;

%% ---- load the primary model cells -----------------------------------------
P = struct();
for k = 1:5
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end

metricNames = {'AUC', 'COD', 'MAE', 'Brier'};
rows = {};

for coh = {'postop', 'intraop'}
    wantCond = 1; if strcmp(coh{1}, 'intraop'), wantCond = 0; end
    nm = sprintf('seg_PAM_%s', coh{1});
    T = P.(nm).traj;  T = T(T.cond == wantCond & ~isnan(T.obs) & ~isnan(T.pred), :);
    F = P.(nm).flat;  F = F(F.cond == wantCond & ~isnan(F.y)   & ~isnan(F.p),   :);

    fprintf('\n%s: %d trajectories / %d rows, %d hemispheres, %d patients\n', ...
        coh{1}, height(T), height(F), ...
        numel(unique(T.hemID)), numel(unique(T.Code)));

    for lev = {'hemID', 'Code'}
        gT = T.(lev{1});  gF = F.(lev{1});
        g  = unique(gT);  nG = numel(g);
        rT = cell(nG,1);  rF = cell(nG,1);
        for i = 1:nG
            rT{i} = find(gT == g(i));
            rF{i} = find(gF == g(i));
        end
        idx = randi(nG, B, nG);

        pt = local_metrics(T.obs, T.pred, double(F.y), F.p);
        bs = nan(B, 4);
        for b = 1:B
            st = vertcat(rT{idx(b,:)});  sf = vertcat(rF{idx(b,:)});
            if numel(st) < 10 || numel(unique(F.y(sf))) < 2, continue; end
            bs(b,:) = local_metrics(T.obs(st), T.pred(st), double(F.y(sf)), F.p(sf));
        end
        jk = nan(nG, 4);
        for i = 1:nG
            sel = setdiff(1:nG, i);
            st = vertcat(rT{sel});  sf = vertcat(rF{sel});
            if numel(st) < 10 || numel(unique(F.y(sf))) < 2, continue; end
            jk(i,:) = local_metrics(T.obs(st), T.pred(st), double(F.y(sf)), F.p(sf));
        end

        levLabel = 'hemisphere'; if strcmp(lev{1}, 'Code'), levLabel = 'patient'; end
        fprintf('  clustered on %-10s (%d clusters)\n', levLabel, nG);
        for m = 1:4
            [lo, hi] = local_bca(bs(:,m), pt(m), jk(:,m), 0.05);
            sc = 1; if m == 2, sc = 100; end
            fprintf('    %-6s %8.4f  [%8.4f, %8.4f]   width %7.4f\n', ...
                metricNames{m}, pt(m)*sc, lo*sc, hi*sc, (hi-lo)*sc);
            rows = [rows; {coh{1}, levLabel, nG, metricNames{m}, ...
                pt(m)*sc, lo*sc, hi*sc, (hi-lo)*sc}]; %#ok<AGROW>
        end
    end
end

SENS = cell2table(rows, 'VariableNames', ...
    {'cohort','clustering','nClusters','metric','est','lo','hi','width'});

%% ---- widening factor -------------------------------------------------------
fprintf('\n============ INTERVAL WIDTH: patient vs hemisphere ============\n');
fprintf('%-9s %-6s %10s %10s %8s\n', 'cohort', 'metric', 'hem width', 'pat width', 'ratio');
for coh = {'postop', 'intraop'}
    for m = 1:4
        a = SENS.width(strcmp(SENS.cohort, coh{1}) & strcmp(SENS.clustering, 'hemisphere') ...
            & strcmp(SENS.metric, metricNames{m}));
        b = SENS.width(strcmp(SENS.cohort, coh{1}) & strcmp(SENS.clustering, 'patient') ...
            & strcmp(SENS.metric, metricNames{m}));
        if isempty(a) || isempty(b), continue; end
        fprintf('%-9s %-6s %10.4f %10.4f %8.2fx\n', coh{1}, metricNames{m}, a, b, b/a);
    end
end

save(fullfile(repoRoot, 'supp_wpe_patient_level_sensitivity.mat'), 'SENS', 'B');
fprintf('\n==== saved supp_wpe_patient_level_sensitivity.mat ====\n');

%% ---- local functions -------------------------------------------------------
function v = local_metrics(obs, pred, y, p)
v = nan(1,4);
v(1) = local_auc(y, p);
v(2) = getCoD(pred, obs);
v(3) = mean(abs(pred - obs));
v(4) = mean((p - y).^2);
end

function a = local_auc(y, p)
np = sum(y == 1); nn = sum(y == 0);
if np == 0 || nn == 0, a = NaN; return; end
r = tiedrank(p);
a = (sum(r(y == 1)) - np*(np+1)/2) / (np*nn);
end

function [lo, hi] = local_bca(v, theta, jkv, alpha)
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv) < 3, lo = NaN; hi = NaN; return; end
z0 = norminv(max(min(mean(v < theta), 1-1e-6), 1e-6));
jb = mean(jkv);
num = sum((jb - jkv).^3); den = 6*(sum((jb - jkv).^2))^1.5;
acc = 0; if den > 0, acc = num/den; end
zl = norminv(alpha/2); zu = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+zl)/(1-acc*(z0+zl)));
a2 = normcdf(z0 + (z0+zu)/(1-acc*(z0+zu)));
a1 = max(min(a1, 1-1e-6), 1e-6); a2 = max(min(a2, 1-1e-6), 1e-6);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
