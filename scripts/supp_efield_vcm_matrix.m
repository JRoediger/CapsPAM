% supp_efield_vcm_matrix.m
%
% Runs the E-field ablation rung (WP-A / M3) across all three delivered
% volume-conductor models, with two predictor definitions each, under the
% decided primary configuration: train=2 pooled, (cond|hemID) random effects,
% evaluated on postop (test=0) and intraop (test=1).
%
%   VCMs      : homogeneous (CC4 grey-matter conductivity) | SynthSeg | SPM
%   Predictors (set PREDS in the caller; default ["VTA","FIELD"]):
%     VTA      = % of each segment's 100 fibres above 200 V/m
%     FIELD    = linear mean per-fibre peak field per segment, scaled by amplitude
%     LOGFIELD = mean of log1p(field) after amplitude scaling -- the aggregation
%                fix that outperformed both of the above on intraop in Aug 2026
%
% Intraop fields come from supp_vta_intraop_features_allvcm.m (indices 1:352);
% postop fields from supp_vta_postop_features_allvcm.m
% (indices 353:528). This splice matters: the postop half of
% supp_wpa_vta_fibermax_gmfixed_full.mat was verified byte-identical to the
% SPM postop checkpoint, so earlier "homogeneous" postop numbers were in fact
% computed on SPM fields. Each VCM here uses its own postop fields.
%
% Row scaffold (dataComb 7392 x, ovComb 528) is reused from the distance
% pipeline's pooled checkpoint so every model in the ablation sits on an
% identical sample and row order; its dist_* columns are ignored here.

clearvars -except PREDS; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
REF_MA     = 1.0;      % all three new sets solved at 1.0 mA (probe_ref_current.m)
VTA_THRESH = 200;      % V/m -- the standard 0.2 V/mm clinical VTA convention
AMPS       = 0.5:0.5:7;

%% Row scaffold
Sc = load(fullfile(repoRoot, 'supp_distance_tipcorrected_features.mat'));
dataComb = Sc.dataComb; ovComb = Sc.ovComb;
fprintf('Scaffold: dataComb %d rows, ovComb %d trajectories (%d intraop, %d postop)\n', ...
    height(dataComb), height(ovComb), sum(ovComb.cond==0), sum(ovComb.cond==1));

%% Alignment check against the checkpoint ordering
Sref = load(fullfile(repoRoot, 'supp_wpa_vta_fibermax_spm_postop_full.mat'));
keyA = string(ovComb.Code)+"|"+string(ovComb.Side)+"|"+string(ovComb.Contact);
keyB = string(Sref.ov_post.Code)+"|"+string(Sref.ov_post.Side)+"|"+string(Sref.ov_post.Contact);
nMis = sum(keyA ~= keyB);
fprintf('Row-order alignment vs fiber_max checkpoints: %d/%d mismatches\n', nMis, numel(keyA));
if nMis > 0, error('row order differs -- positional splice unsafe'); end

% Intraop halves are the UNSHIFTED extractions from
% supp_vta_intraop_features_allvcm.m. The pre-existing *_shifted_full
% checkpoints are NOT used: the 0.5mm tip-to-contact-centre correction is
% already applied during field generation (JR_intraop_VTAs_pipeline.py sets
% TipPosition = Tip + tip_shift), so those checkpoints apply it twice. All
% three caches were confirmed to share per-trajectory affines, so this
% baked-in shift is common to all of them. Postop needs no shift at all
% (Lead-DBS reco.scrf.coords_mm are already contact centres).
vcms = { ...
  'homogeneous', 'supp_vta_fibermax_homog_intraop.mat',    'supp_vta_fibermax_homog_postop.mat'; ...
  'synthseg',    'supp_vta_fibermax_synthseg_intraop.mat', 'supp_vta_fibermax_synthseg_postop.mat'; ...
  'spm',         'supp_vta_fibermax_spm_intraop.mat',      'supp_vta_fibermax_spm_postop_reextract.mat'};

settings = struct();
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run = 2:10; settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true;
settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false; settings.useemg = false;
settings.randomEffects = 'cond|hemID';     % DECIDED: primary configuration
settings.train = 2;
settings.n.intra = 5054; settings.n.post = 2576;

efCols = arrayfun(@(k) sprintf('ef_%d', k), 1:10, 'UniformOutput', false);
if ~exist('PREDS','var') || isempty(PREDS), PREDS = ["VTA","FIELD"]; end
tagOut = ''; if isequal(PREDS, "LOGFIELD"), tagOut = '_logfield'; end
R = struct();

for v = 1:size(vcms,1)
    vcm = vcms{v,1};
    Si = load(fullfile(repoRoot, vcms{v,2}));   % intraop
    Sp = load(fullfile(repoRoot, vcms{v,3}));   % postop
    fmI = Si.fiberMaxAll; fmP = Sp.fiberMaxAll;
    fm = cell(528,1);
    fm(1:352)   = fmI(1:352);
    fm(353:528) = fmP(353:528);
    cov = sum(~cellfun(@isempty, fm));
    fprintf('\n################ VCM: %s (fiber_max coverage %d/528: %d intraop, %d postop) ################\n', ...
        vcm, cov, sum(~cellfun(@isempty,fm(1:352))), sum(~cellfun(@isempty,fm(353:528))));

    if ~exist('PREDS','var') || isempty(PREDS), PREDS = ["VTA", "FIELD"]; end
    for pred = PREDS
        feat = nan(528, 10, numel(AMPS));
        for i = 1:528
            if isempty(fm{i}), continue; end
            if pred == "VTA"
                feat(i,:,:) = vta_segment_pct(fm{i}, AMPS, REF_MA, VTA_THRESH);
            elseif pred == "FIELD"
                feat(i,:,:) = mean(fm{i}, 2) * (AMPS / REF_MA);   % [10x1]*[1x14]
            else   % LOGFIELD: log1p AFTER amplitude scaling, then average over fibres.
                % This is the aggregation fix from the Aug 2026 diagnostic: per-fibre
                % field is heavy-tailed (~1/r^2 near the contact), so a plain linear
                % mean lets a few near-contact fibres dominate before a LINEAR PCA.
                for a = 1:numel(AMPS)
                    feat(i,:,a) = mean(log1p(fm{i} * (AMPS(a)/REF_MA)), 2)';
                end
            end
        end
        flat = nan(height(dataComb), 10);
        for i = 1:528
            flat((i-1)*14 + (1:14), :) = squeeze(feat(i,:,:))';
        end
        dC = dataComb; oC = ovComb;
        for k = 1:10
            dC.(efCols{k}) = flat(:,k);
            oC.(efCols{k}) = squeeze(feat(:,k,1));   % trajectory-level placeholder
        end
        % run_looAnalysis unconditionally fits a secondary "intraop -> postop
        % regression" baseline (line ~158) that this comparison does not use;
        % it needs the column to exist. Same placeholder the distance pipeline
        % uses -- its output (introppred) is meaningless here and ignored.
        oC.intraopthresh = oC.ClinAny;

        sB = settings;
        sB.mdl.predictor = [{'Amplitude'}, efCols];
        for testCond = [0, 1]
            label = "postop"; if testCond == 1, label = "intraop"; end
            sT = definemdlfm(setfield(sB, 'test', testCond)); %#ok<SFLD>
            [dOut, ovOut] = run_looAnalysis(dC, oC, sT, flat);
            [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
            fprintf('  %-9s %-5s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  n=%d\n', ...
                vcm, pred, label, st.AUC, st.R2*100, st.MAE, st.n);
            key = matlab.lang.makeValidName(sprintf('%s_%s_%s', vcm, pred, label));
            R.(key).stats = st;
            if testCond == 0
                try
                    ovR = ovOut; ovR.Contact = categorical(ovR.Contact);
                    rk = topBottomAccuracy_new(ovR, '1', 1);
                    rr = rk(strcmp(rk.contactMode,'dir_level') & strcmp(rk.mode,'bottom'), :);
                    fprintf('  %-9s %-5s ranking: dir_level/bottom = %.1f%% (chance %.1f%%, p=%.3g)\n', ...
                        vcm, pred, rr.acc_pct, rr.chance_pct, rr.pval);
                    R.(key).ranking = rk;
                catch ME
                    fprintf('  WARN ranking failed (%s): %s\n', key, ME.message);
                end
            end
            save(fullfile(repoRoot, sprintf('supp_efield_vcm_matrix_results%s.mat', tagOut)), 'R');
        end
    end
end

save(fullfile(repoRoot, 'supp_efield_vcm_matrix_results.mat'), 'R');
fprintf('\n==== E-field VCM matrix complete; saved supp_efield_vcm_matrix_results.mat ====\n');
