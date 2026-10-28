% supp_wpe_patient_level_contrasts.m
%
% WP-E / WP-B -- do the PAIRED model contrasts survive patient-level clustering?
%
% WHY THIS AND NOT THE MARGINAL INTERVALS. supp_wpe_patient_level_sensitivity.m
% showed that resampling patients rather than hemispheres widens the MARGINAL
% intervals by 7-25%, and pushes the postoperative COD lower bound just below
% zero (38.3% [-0.02, 64.5] with 11 patients). But the claims the manuscript
% actually makes are CONTRASTS -- PAM versus distance, versus VTA, versus field
% -- and a paired contrast is far less sensitive to the clustering level,
% because both models are scored on the SAME resampled clusters and the shared
% between-patient variation cancels. A marginal interval carries that variation
% in full; a difference mostly does not.
%
% So this script asks the question that matters for the response to R1-4:
% does "PAM beats distance postoperatively" hold when patients, not
% hemispheres, are resampled?
%
% DESIGN. One set of draws per cohort per clustering level, shared across all
% cells, so every contrast is paired. B=5000, BCa with a leave-one-cluster-out
% jackknife. For each contrast the two cells are restricted to the rows valid
% in BOTH, so the difference is computed on a common scoring set.
%
% Basis: supp_ablation_preds_mre_shard*.mat (marginalizeRE = true).
%
% Usage:  matlab -batch "run('scripts/supp_wpe_patient_level_contrasts.m')"
% Saves:  supp_wpe_patient_level_contrasts.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
B = 5000;

%% ---- load ------------------------------------------------------------------
P = struct();
for k = 1:5
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end

% contrasts that carry the manuscript's claims
contrasts = { ...
    'seg_PAM', 'seg_distance', 'vs distance'; ...
    'seg_PAM', 'seg_vta',      'vs VTA'; ...
    'seg_PAM', 'seg_field',    'vs mean field'; ...
    'seg_PAM', 'seg_angle',    'vs rotation'; ...
    'seg_PAM', 'one_PAM',      'vs whole-PLIC PAM'; ...
    'seg_PAM', 'M0_amplitude', 'vs amplitude only'};

metricNames = {'COD', 'MAE', 'AUC', 'Brier'};
rows = {};

for coh = {'postop', 'intraop'}
    wantCond = 1; if strcmp(coh{1}, 'intraop'), wantCond = 0; end
    fprintf('\n================ %s ================\n', coh{1});

    for lev = {'hemID', 'Code'}
        levLabel = 'hemisphere'; if strcmp(lev{1}, 'Code'), levLabel = 'patient'; end

        % shared draws for this cohort x clustering level
        ref = P.(sprintf('seg_PAM_%s', coh{1}));
        gAll = unique(ref.traj.(lev{1})(ref.traj.cond == wantCond));
        nG = numel(gAll);
        idx = randi(nG, B, nG);
        fprintf('\n  resampling %s (%d clusters)\n', levLabel, nG);
        fprintf('  %-20s %-6s %9s %10s %10s %5s\n', 'contrast', 'metric', 'delta', 'lo', 'hi', 'sig');

        for c = 1:size(contrasts, 1)
            nmA = sprintf('%s_%s', contrasts{c,1}, coh{1});
            nmB = sprintf('%s_%s', contrasts{c,2}, coh{1});
            if ~isfield(P, nmA) || ~isfield(P, nmB), continue; end
            A = P.(nmA); Bc = P.(nmB);

            % common scoring set: rows valid in BOTH cells
            TA = A.traj; TB = Bc.traj; FA = A.flat; FB = Bc.flat;
            assert(height(TA) == height(TB) && height(FA) == height(FB), 'table sizes differ');
            assert(isequal(TA.hemID, TB.hemID), 'trajectory order differs');
            kT = TA.cond == wantCond & ~isnan(TA.obs) & ~isnan(TA.pred) & ~isnan(TB.pred);
            kF = FA.cond == wantCond & ~isnan(FA.y) & ~isnan(FA.p) & ~isnan(FB.p);

            obs = TA.obs(kT); pA = TA.pred(kT); pB = TB.pred(kT); gT = TA.(lev{1})(kT);
            y = double(FA.y(kF)); qA = FA.p(kF); qB = FB.p(kF); gF = FA.(lev{1})(kF);

            rT = cell(nG,1); rF = cell(nG,1);
            for i = 1:nG
                rT{i} = find(gT == gAll(i));
                rF{i} = find(gF == gAll(i));
            end

            dpt = local_delta(obs, pA, pB, y, qA, qB);
            bs = nan(B, 4);
            for b = 1:B
                st = vertcat(rT{idx(b,:)}); sf = vertcat(rF{idx(b,:)});
                if numel(st) < 10 || numel(unique(y(sf))) < 2, continue; end
                bs(b,:) = local_delta(obs(st), pA(st), pB(st), y(sf), qA(sf), qB(sf));
            end
            jk = nan(nG, 4);
            for i = 1:nG
                sel = setdiff(1:nG, i);
                st = vertcat(rT{sel}); sf = vertcat(rF{sel});
                if numel(st) < 10 || numel(unique(y(sf))) < 2, continue; end
                jk(i,:) = local_delta(obs(st), pA(st), pB(st), y(sf), qA(sf), qB(sf));
            end

            for m = 1:4
                [lo, hi] = local_bca(bs(:,m), dpt(m), jk(:,m), 0.05);
                sig = ''; if (lo*hi) > 0, sig = '*'; end
                fprintf('  %-20s %-6s %9.4f %10.4f %10.4f %5s\n', ...
                    contrasts{c,3}, metricNames{m}, dpt(m), lo, hi, sig);
                rows = [rows; {coh{1}, levLabel, contrasts{c,3}, metricNames{m}, ...
                    dpt(m), lo, hi, double((lo*hi) > 0)}]; %#ok<AGROW>
            end
        end
    end
end

CON = cell2table(rows, 'VariableNames', ...
    {'cohort','clustering','contrast','metric','delta','lo','hi','sig'});
save(fullfile(repoRoot, 'supp_wpe_patient_level_contrasts.mat'), 'CON', 'B');

%% ---- does significance survive the switch? --------------------------------
fprintf('\n============ SIGNIFICANCE: hemisphere vs patient ============\n');
fprintf('%-9s %-20s %-6s %10s %10s %s\n', 'cohort','contrast','metric','hem','patient','change');
flipped = 0;
for i = 1:height(CON)
    if ~strcmp(CON.clustering{i}, 'hemisphere'), continue; end
    j = find(strcmp(CON.cohort, CON.cohort{i}) & strcmp(CON.clustering, 'patient') & ...
             strcmp(CON.contrast, CON.contrast{i}) & strcmp(CON.metric, CON.metric{i}), 1);
    if isempty(j), continue; end
    sh = 'ns'; if CON.sig(i), sh = 'sig'; end
    sp = 'ns'; if CON.sig(j), sp = 'sig'; end
    tag = ''; if CON.sig(i) ~= CON.sig(j), tag = '  <== CHANGES'; flipped = flipped + 1; end
    fprintf('%-9s %-20s %-6s %10s %10s %s\n', CON.cohort{i}, CON.contrast{i}, ...
        CON.metric{i}, sh, sp, tag);
end
fprintf('\n%d of %d contrast-metric cells change significance.\n', flipped, sum(strcmp(CON.clustering,'hemisphere')));
fprintf('\n==== saved supp_wpe_patient_level_contrasts.mat ====\n');

%% ---- local functions -------------------------------------------------------
function d = local_delta(obs, pA, pB, y, qA, qB)
d = nan(1,4);
d(1) = (getCoD(pA, obs) - getCoD(pB, obs)) * 100;
d(2) = mean(abs(pA - obs)) - mean(abs(pB - obs));
d(3) = local_auc(y, qA) - local_auc(y, qB);
d(4) = mean((qA - y).^2) - mean((qB - y).^2);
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
