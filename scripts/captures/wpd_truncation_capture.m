% wpd_truncation_capture.m
%
% WP-D (R1-2, R1-3, R2-4) — capture out-of-fold predictions for the outcome-
% construction sensitivity analysis, so the cluster bootstrap can put patient-
% level confidence intervals on it. R1-2 asks for the sensitivity analysis
% "with patient-level confidence intervals"; the August run produced the point
% estimates but no intervals, and predates the decision to make (cond|hemID)
% the primary model (see WPB_WPD_Analysis_Summary.md Sections 2.6 and 3.8).
%
% GRID: {full, truncated} x {fixed effects, (cond|hemID)} x {postop, intraop}
% = 8 cells, all on the primary PAM model (ten diameter-weighted CST segments,
% 4 PCs, train=2 pooled). Nothing else varies.
%
% Sharded by truncation level so the two levels run as parallel processes,
% each loading its own data once:
%   matlab -batch "SHARD=1; run('scripts/wpd_truncation_capture.m')"  % full
%   matlab -batch "SHARD=2; run('scripts/wpd_truncation_capture.m')"  % truncated
%
% Saves per cell, matching ablation_capture_preds.m's layout so
% ablation_bootstrap.m's machinery applies unchanged:
%   .traj  trajectory level (Code, hemID, cond, Contact, obs, pred) -> COD, MAE
%   .flat  row level (Code, hemID, cond, y, p)                      -> AUC
%   .stats mdl_stats point estimates, as an independent cross-check
%   .rank  topBottomAccuracy_new table (postop only; it bootstraps hemID
%          groups itself, so ranking CIs come from there, not from
%          wpd_truncation_bootstrap.m)
%
% NOTE on the trajectory-level target: overview.ClinAny is the continuous
% observed threshold, taken from ClinDouble (loadpamdata.m), which truncation
% never touches. The same trajectories with the same observed thresholds are
% therefore scored in both constructions -- COD and MAE are exactly paired.
% The row-level AUC is NOT paired in that sense: truncation censors
% suprathreshold rows to NaN, so the two constructions score different row
% populations. That is the substance of the comparison, not a defect, but it
% means the AUC contrast must be read as "AUC over this construction's own
% risk set" rather than as a like-for-like difference.
%
% NOTE (8 Oct 2026): the shipped .mat from this script was produced BEFORE
% settings.marginalizeRE was added, i.e. with held-out predictions evaluated at
% a random-effects vector of zero. That setting now defaults to TRUE, so a fresh
% run of this script produces population-average probabilities instead. The
% trajectory-level outputs (thresholds, and so COD, MAE and ranking) are
% bit-identical either way; the row-level .flat probabilities are not, so Brier
% and calibration computed from a fresh run will differ from the shipped file.
% Set marginalizeRE = false explicitly to reproduce the shipped .mat exactly.

clearvars -except SHARD; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');   % topBottomAccuracy_new's bootstrap is the stochastic part
set(0, 'DefaultFigureVisible', 'off');   % mdl_stats/topBottom plot; -batch only

if ~exist('SHARD', 'var'), SHARD = 0; end
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m

%% Primary model settings (run_all.m paper configuration, verbatim)
base = struct();
base.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4;
base.pamdata.Diam_load = 2:10; base.pamdata.Diam_run = 2:10;
base.pamdata.interp = 'linear';
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.useemg = false;
base.train = 2;
base.n.intra = 5054; base.n.post = 2576;
base.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% Grid
truncLevels = [false true];
if SHARD > 0
    truncLevels = truncLevels(SHARD);
    fprintf('SHARD %d -> truncate = %d\n', SHARD, truncLevels);
end
reLevels = {'none', 'cond|hemID'};

outFile = fullfile(ckDir, sprintf('supp_wpd_truncation_preds_mre_shard%d.mat', SHARD));
P = struct();

for tr = truncLevels
    trName = 'full'; if tr, trName = 'trunc'; end

    % Load once per truncation level. loadpamdata applies the truncation
    % transform internally (settings.truncate), so each level needs its own
    % load; the PAM features themselves are identical across levels.
    sL = base; sL.truncate = tr; sL.randomEffects = 'none'; sL.test = 0;
    sL = definemdlfm(sL);
    [dBase, PAMload, ovBase] = loadpamdata(sL);
    [PAM, sL] = interpPAMdata(PAMload, sL);
    PAM = reshape(PAM, [], sL.pamdata.nrun)';
    wPAM = ApplyDiamWeightPAM(PAM, sL);

    % Class balance, for the supplementary table (Section 3.3 of the summary).
    for c = [1 0]
        cn = 'postop'; if c == 0, cn = 'intraop'; end
        sel = dBase.cond == c;
        y = dBase.ClinAny(sel);
        fprintf('%s / %s: %d rows, %d positive (%.1f%%), %d censored NaN\n', ...
            trName, cn, sum(sel), sum(y == 1), ...
            100*sum(y == 1)/sum(~isnan(y)), sum(isnan(y)));
    end

    for r = 1:numel(reLevels)
        reName = 'fixed'; if ~strcmp(reLevels{r}, 'none'), reName = 'condhem'; end

        for testCond = [0 1]
            label = 'postop'; if testCond == 1, label = 'intraop'; end
            key = sprintf('%s_%s_%s', trName, reName, label);

            s = base;
            s.truncate = tr;
            s.randomEffects = reLevels{r};
            s.test = testCond;
            s.mdl.predictor = [{'Amplitude'}, ...
                arrayfun(@(i) sprintf('f_%d', i), 1:10, 'UniformOutput', false)];
            s = definemdlfm(s);

            fprintf('\n--- %s   fm: %s\n', key, s.fm);
            t0 = tic;
            try
                [dOut, ovOut, glme] = run_looAnalysis(dBase, ovBase, s, wPAM);
                [st, ~, ovOut] = mdl_stats(dOut, ovOut, s);

                P.(key).fm = s.fm;
                P.(key).truncate = tr;
                P.(key).randomEffects = reLevels{r};
                P.(key).testCond = testCond;
                P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), ...
                    double(ovOut.cond), string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                    'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
                P.(key).flat = table(string(dOut.Code), string(dOut.hemID), ...
                    double(dOut.cond), dOut.ClinAny, dOut.yhat, ...
                    'VariableNames', {'Code','hemID','cond','y','p'});
                P.(key).stats = st;
                P.(key).coefTable = dataset2table_safe(glme);

                % Ranking accuracy: postop only (directional contacts exist
                % only there). Its own 5000-draw bootstrap resamples hemID
                % groups, i.e. the same hemisphere clustering used downstream.
                if testCond == 0
                    P.(key).rank = topBottomAccuracy_new(ovOut, '1', 1, 5000, 0.05);
                    dl = P.(key).rank(P.(key).rank.contactMode == "dir_level" & ...
                                      P.(key).rank.mode == "bottom", :);
                    fprintf('  ranking dir_level/bottom: %.1f%% [%.1f %.1f]\n', ...
                        dl.acc_pct, dl.acc_ci_lo, dl.acc_ci_hi);
                end

                fprintf('  AUC=%.3f  COD=%.1f%%  MAE=%.3f mA  (n=%d, %.1f min)\n', ...
                    st.AUC, st.R2*100, st.MAE, st.n, toc(t0)/60);
            catch ME
                fprintf('  FAILED %s: %s\n', key, ME.message);
                P.(key).error = ME.message;
            end
            close all;
            save(outFile, 'P', '-v7.3');
        end
    end
end

fprintf('\n==== WP-D capture complete (shard %d) -> %s ====\n', SHARD, outFile);

%% ---- local functions ----
function T = dataset2table_safe(glme)
% Coefficient table in a form that survives save/load for either a
% GeneralizedLinearMixedModel (dataset) or a plain table.
try
    C = glme.Coefficients;
    if isa(C, 'dataset'), C = dataset2table(C); end
    T = C;
catch
    T = table();
end
end
