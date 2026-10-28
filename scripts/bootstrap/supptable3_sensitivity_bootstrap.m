% supptable3_sensitivity_bootstrap.m  —  Hemisphere-level bootstrap CIs for Suppl. Table 3
%
% Re-runs the sensitivity variants of _superseded/supptable3_sensitivity.m (same base
% settings; primary model = train 2, (cond|hemID), marginalizeRE on), keeps
% the out-of-fold predictions, and computes 95% BCa confidence intervals for
% AUC, COD and MAE by resampling hemispheres (B = 5000, jackknife
% acceleration), exactly as ablation_bootstrap.m does for the ablation.
%
% Variants: primary, EMG-derived thresholds, intraop-only, postop-only,
% dysarthria-extended endpoint, and the internal patient-level random
% intercept ((cond|hemID) + (1|Code)).
%
% Outputs (results/supptable3_sensitivity/):
%   supptable3_sensitivity_bootstrap.mat          — predictions, bootstrap draws, table
%   supptable3_sensitivity_ci.xlsx    — point estimates with BCa intervals
%
% Usage:  run setupPath; run scripts/supptable3_bootstrap   (~25 min)

clearvars; close all;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
outDir = fullfile(repoRoot, 'results', 'supptable3_sensitivity'); if ~exist(outDir, 'dir'), mkdir(outDir); end
B = 5000; alpha = 0.05;

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
base.pth_clindata      = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata       = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC        = 4;
base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run  = 2:10;
base.pamdata.interp    = 'linear';
base.threshintp        = true;
base.threshcorrect     = true;
base.applypca          = true;
base.ncomp             = 4;
base.n.intra           = 5054;
base.n.post            = 2576;
base.mdl.predictor     = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 1. Run variants, keep predictions
fprintf('Loading data (3 passes)\n');
data_primary = load_pam_data(base, false, {"Kapsel","(Kapsel)"});
data_emg     = load_pam_data(base, true,  {"Kapsel","(Kapsel)"});
data_dysarth = load_pam_data(base, false, {"Kapsel","(Kapsel)","Dysarthrie_any"});

spec = { ...
    'primary',      data_primary, 2, [0 1], false; ...
    'emg',          data_emg,     2, [0 1], false; ...
    'intraop_only', data_primary, 1, [1],   false; ...
    'postop_only',  data_primary, 0, [0],   false; ...
    'dysarthria',   data_dysarth, 2, [0 1], false; ...
    'mixed',        data_primary, 2, [0 1], true};

PRED = struct();
for v = 1:size(spec, 1)
    nm = spec{v,1}; data = spec{v,2}; train_val = spec{v,3}; arms = spec{v,4}; random_code = spec{v,5};
    fprintf('\n--- %s ---\n', nm);
    for test_val = arms
        s = data.s; s.train = train_val; s.test = test_val; s = definemdlfm(s);
        if random_code
            s.fm = [s.fm, ' + (1|Code)']; s.hasRandomEffects = true; s.marginalizeRE = false;
        end
        rng(42, 'twister'); t0 = tic;
        [d_iter, ov_iter, ~, ~] = run_looAnalysis(data.d, data.ov, s, data.wPAM);
        testCond = double(test_val == 0);                    % settings.test 0 -> postop (cond 1)
        F = d_iter(d_iter.cond == testCond & ~isnan(d_iter.yhat) & ~isnan(d_iter.ClinAny), {'hemID','ClinAny','yhat'});
        T = ov_iter(ov_iter.cond == testCond & ~isnan(ov_iter.yhat) & ~isnan(ov_iter.ClinAny), {'hemID','ClinAny','yhat'});
        F.Properties.VariableNames = {'hemID','y','p'}; T.Properties.VariableNames = {'hemID','obs','pred'};
        key = 'intraop'; if testCond == 1, key = 'postop'; end
        PRED.(nm).(key) = struct('F', F, 'T', T);
        fprintf('  %s: AUC=%.3f COD=%.1f%% MAE=%.3f  (%d rows, %d traj, %d hem)  [%.0fs]\n', key, ...
            local_auc(F.y, F.p), 100*getCoD(T.pred, T.obs), mean(abs(T.pred - T.obs)), height(F), height(T), numel(unique(T.hemID)), toc(t0));
    end
end

%% 2. Hemisphere bootstrap (shared draws per cohort)
rng(42, 'twister');
res = {};
boot = struct();
for v = 1:size(spec, 1)
    nm = spec{v,1};
    for key = fieldnames(PRED.(nm))'
        F = PRED.(nm).(key{1}).F; T = PRED.(nm).(key{1}).T;
        hems = unique(T.hemID); nH = numel(hems);
        rowsT = cell(nH,1); rowsF = cell(nH,1);
        for h = 1:nH, rowsT{h} = find(T.hemID == hems(h)); rowsF{h} = find(F.hemID == hems(h)); end
        pt = [local_auc(F.y, F.p), getCoD(T.pred, T.obs), mean(abs(T.pred - T.obs))];
        idx = randi(nH, B, nH); bs = nan(B, 3);
        for b = 1:B
            rt = vertcat(rowsT{idx(b,:)}); rf = vertcat(rowsF{idx(b,:)});
            if numel(rt) < 10 || numel(unique(F.y(rf))) < 2, continue; end
            bs(b,:) = [local_auc(F.y(rf), F.p(rf)), getCoD(T.pred(rt), T.obs(rt)), mean(abs(T.pred(rt) - T.obs(rt)))];
        end
        jk = nan(nH, 3);
        for h = 1:nH
            sel = setdiff(1:nH, h); rt = vertcat(rowsT{sel}); rf = vertcat(rowsF{sel});
            jk(h,:) = [local_auc(F.y(rf), F.p(rf)), getCoD(T.pred(rt), T.obs(rt)), mean(abs(T.pred(rt) - T.obs(rt)))];
        end
        boot.(nm).(key{1}) = struct('pt', pt, 'bs', bs, 'jk', jk, 'nHem', nH);
        mn = {'AUC','COD','MAE'}; sc = [1 100 1];
        for m = 1:3
            [lo, hi] = local_bca(bs(:,m), pt(m), jk(:,m), alpha);
            res(end+1, :) = {nm, key{1}, mn{m}, pt(m)*sc(m), lo*sc(m), hi*sc(m), nH}; %#ok<AGROW>
            fprintf('  %-13s %-8s %-4s %8.3f  [%8.3f %8.3f]  (nHem=%d)\n', nm, key{1}, mn{m}, pt(m)*sc(m), lo*sc(m), hi*sc(m), nH);
        end
    end
end
CI = cell2table(res, 'VariableNames', {'variant','cohort','metric','estimate','bca_lo','bca_hi','nHem'});
save(fullfile(outDir, 'supptable3_sensitivity_bootstrap.mat'), 'PRED', 'boot', 'CI', 'B', '-v7.3');
xlsxPath = fullfile(outDir, 'supptable3_sensitivity_ci.xlsx'); if exist(xlsxPath, 'file'), delete(xlsxPath); end
writetable(CI, xlsxPath);
fprintf('\nWrote %s\n', xlsxPath);

%% ---- local functions ----
function data = load_pam_data(base, useemg, SEtype)
s = base; s.useemg = useemg; s.SEtype = SEtype; s.train = 2;
s = definemdlfm(setfield(s, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov] = loadpamdata(s);
[PAM, s] = interpPAMdata(PAMload, s);
PAM = reshape(PAM, [], s.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, s);
data.d = d; data.ov = ov; data.wPAM = wPAM; data.s = s;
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
jbar = mean(jkv);
num = sum((jbar - jkv).^3); den = 6*(sum((jbar - jkv).^2))^1.5;
acc = 0; if den ~= 0, acc = num/den; end
za = norminv(alpha/2); zb = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+za)/(1 - acc*(z0+za))); a2 = normcdf(z0 + (z0+zb)/(1 - acc*(z0+zb)));
a1 = max(min(a1, 0.999), 0.001); a2 = max(min(a2, 0.999), 0.001);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
