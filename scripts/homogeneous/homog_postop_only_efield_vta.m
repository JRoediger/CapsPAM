% homog_postop_only_efield_vta.m
%
% Part C, stage 3 (CapsulePredictor homogeneous-conductor variant): postop-only models
% (settings.train = 0, settings.test = 0: trained and evaluated on the postoperative cohort
% alone, leave-one-patient-out) for the VTA and electric-field feature sets, comparing
%
%   homogeneous : per-fibre peak fields regenerated with CapsulePredictor's E-field engine
%                 (pinned OSS-DBS env, 1 mA single-contact solve, ColeCole4 with the
%                 segmentation flattened to grey matter), checkpoint
%                 results/checkpoints/supp_vta_fibermax_cp_homogeneous_postop.mat
%   spm         : the paper's fields (SPM segmentation, StimSets exports),
%                 results/checkpoints/supp_vta_fibermax_spm_postop_reextract.mat
%
% Predictors: VTA (% fibres >= 200 V/m), FIELD (linear mean of per-fibre peak field),
% LOGFIELD (mean of log1p(field)). Random effects: fixed effects only and (1|hemID), the
% single-condition analogues of the paper's configurations. Metrics: AUC, COD, MAE
% (mdl_stats), Brier score and Brier skill score on the postop rows, and the within-level
% contact ranking (topBottomAccuracy_new). Intraop halves of the feature arrays are filled
% from the matching intraop checkpoints only so that the row scaffold stays complete; they
% enter neither training nor testing here.
%
% Output: results/checkpoints/homog_postop_only_efield_vta.mat (struct R) and a console table.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
P = data_paths();
ck = fullfile(repoRoot, 'results', 'checkpoints');
REF_MA = 1.0; VTA_THRESH = 200; AMPS = 0.5:0.5:7;

Sc = load(fullfile(ck, 'supp_distance_tipcorrected_features.mat'));
dataComb = Sc.dataComb; ovComb = Sc.ovComb;
postRows = find(ovComb.cond == 1);
fprintf('Scaffold: %d rows, %d trajectories (%d postop)\n', height(dataComb), height(ovComb), numel(postRows));

vcms = { ...
    'homogeneous',   'supp_vta_fibermax_homog_intraop.mat', 'supp_vta_fibermax_cp_homogeneous_postop.mat'; ...   % our engine
    'homogeneous_k', 'supp_vta_fibermax_homog_intraop.mat', 'supp_vta_fibermax_homog_postop.mat'; ...            % Konstantin's exports (Aug 2026)
    'spm',           'supp_vta_fibermax_spm_intraop.mat',   'supp_vta_fibermax_spm_postop_reextract.mat'};
PREDS = ["VTA", "FIELD", "LOGFIELD"];

settings = struct();
settings.pth_clindata = fullfile(P.DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata  = fullfile(P.DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run = 2:10; settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true;
settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false; settings.useemg = false;
settings.train = 0; settings.test = 0;                    % postop only, both sides
settings.n.intra = 5054; settings.n.post = 2576;
efCols = arrayfun(@(k) sprintf('ef_%d', k), 1:10, 'UniformOutput', false);

R = struct();
for v = 1:size(vcms, 1)
    vcm = vcms{v, 1};
    Si = load(fullfile(ck, vcms{v, 2})); Sp = load(fullfile(ck, vcms{v, 3}));
    keyA = string(ovComb.Code) + "|" + string(ovComb.Side) + "|" + string(ovComb.Contact);
    keyB = string(Sp.ov_post.Code) + "|" + string(Sp.ov_post.Side) + "|" + string(Sp.ov_post.Contact);
    assert(all(keyA == keyB), 'row order of %s differs from the scaffold', vcms{v, 3});
    fm = cell(height(ovComb), 1);
    fm(1:352) = Si.fiberMaxAll(1:352);
    fm(postRows) = Sp.fiberMaxAll(postRows);
    fprintf('\n################ VCM %s: fiber_max coverage %d/%d postop ################\n', vcm, nnz(~cellfun(@isempty, fm(postRows))), numel(postRows));
    for pred = PREDS
        feat = nan(height(ovComb), 10, numel(AMPS));
        for i = 1:height(ovComb)
            if isempty(fm{i}), continue; end
            switch pred
                case "VTA",      feat(i, :, :) = vta_segment_pct(fm{i}, AMPS, REF_MA, VTA_THRESH);
                case "FIELD",    feat(i, :, :) = mean(fm{i}, 2) * (AMPS / REF_MA);
                case "LOGFIELD", for a = 1:numel(AMPS), feat(i, :, a) = mean(log1p(fm{i} * (AMPS(a) / REF_MA)), 2)'; end
            end
        end
        flat = nan(height(dataComb), 10);
        for i = 1:height(ovComb), flat((i - 1) * 14 + (1:14), :) = squeeze(feat(i, :, :))'; end
        dC = dataComb; oC = ovComb;
        for k = 1:10, dC.(efCols{k}) = flat(:, k); oC.(efCols{k}) = squeeze(feat(:, k, 1)); end
        oC.intraopthresh = oC.ClinAny;                      % placeholder column required by run_looAnalysis
        for re = ["none", "1|hemID"]
            sB = settings; sB.randomEffects = char(re);
            sB.mdl.predictor = [{'Amplitude'}, efCols];
            sT = definemdlfm(sB);
            [dOut, ovOut] = run_looAnalysis(dC, oC, sT, flat);
            [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
            rowsP = dOut.cond == 1 & isfinite(dOut.yhat) & isfinite(double(dOut.ClinAny));
            y = double(dOut.ClinAny(rowsP)); p = dOut.yhat(rowsP);
            brier = mean((p - y) .^ 2); bss = 1 - brier / mean((mean(y) - y) .^ 2);
            key = matlab.lang.makeValidName(sprintf('%s_%s_%s', vcm, pred, re));
            R.(key) = struct('vcm', vcm, 'pred', char(pred), 're', char(re), 'stats', st, 'brier', brier, 'bss', bss, 'n_rows', nnz(rowsP));
            rk = []; rr = [];
            try
                ovR = ovOut; ovR.Contact = categorical(ovR.Contact);
                rk = topBottomAccuracy_new(ovR, '1', 1);
                rr = rk(strcmp(rk.contactMode, 'dir_level') & strcmp(rk.mode, 'bottom'), :);
                R.(key).ranking = rk;
            catch ME
                fprintf('  WARN ranking failed (%s): %s\n', key, ME.message);
            end
            if ~isempty(rr)
                fprintf('  %-11s %-8s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  Brier=%.4f BSS=%.3f  rank dir_level/bottom=%.1f%%  n=%d\n', vcm, pred, re, st.AUC, st.R2 * 100, st.MAE, brier, bss, rr.acc_pct, st.n);
            else
                fprintf('  %-11s %-8s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  Brier=%.4f BSS=%.3f  n=%d\n', vcm, pred, re, st.AUC, st.R2 * 100, st.MAE, brier, bss, st.n);
            end
            save(fullfile(ck, 'homog_postop_only_efield_vta.mat'), 'R');
        end
    end
end
fprintf('\n==== postop-only efield/vta, homogeneous vs spm: saved results/checkpoints/homog_postop_only_efield_vta.mat ====\n');
