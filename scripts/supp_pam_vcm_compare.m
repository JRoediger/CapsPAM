% supp_pam_vcm_compare.m
%
% PAM ablation rung (M6) under the decided primary configuration -- train=2
% pooled, (cond|hemID), evaluated on postop (test=0) and intraop (test=1) --
% for both delivered volume-conductor models:
%
%   published   : IntraOP/PostOP_PA_CC4_comb_*        (SPM segmentation)
%   homogeneous : IntraOP/PostOP_PA_CC4_GM_homogeneous_*
%                 (Cole-Cole-4 grey-matter conductivity, no segmentation;
%                  intraop = GM_cut_micro_DMG_corr, postop = GM_CC4_Sahin_CST_push)
%
% Rebuilds the 8 Sep 2026 comparison, whose scripts were written in a session
% scratchpad that has since been cleared (only the .mat/.log outputs survived).
% Selects the PAM dataset through settings.pamdata.variant (added to
% loadpamdata.m for this purpose; omitted/empty reproduces '_comb_' exactly).
%
% Cohort note: PostOP_PA_CC4_comb covers 184 trajectories / 12 patients while
% PostOP_PA_CC4_GM_homogeneous covers 176 / 11, so the published variant is
% restricted to the homogeneous set's (Code, Side, Contact) trajectories to
% keep the two directly comparable -- the same restriction the 8 Sep run used.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';

base = struct();
base.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4; base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run = 2:10; base.pamdata.interp = 'linear';
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.truncate = false; base.useemg = false;
base.randomEffects = 'cond|hemID';     % DECIDED: primary configuration
base.train = 2;
base.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

variants = { ...
  'published',   '_comb_',            5054, 2576; ...
  'homogeneous', '_GM_homogeneous_',  5054, 2464};

% Reference trajectory set = the homogeneous postop cohort (176 / 11 patients)
Sref = load(fullfile(base.pth_pamdata, 'PostOP_PA_CC4_GM_homogeneous_2.mat'));
fnR = fieldnames(Sref); Tref = Sref.(fnR{1});
refKey = unique(string(Tref.Code) + "|" + string(Tref.Side) + "|" + string(Tref.Contact));
fprintf('Reference postop cohort: %d trajectories, %d patients\n', numel(refKey), numel(unique(string(Tref.Code))));

R = struct();
for v = 1:size(variants,1)
    name = variants{v,1};
    s0 = base;
    s0.pamdata.variant = variants{v,2};
    s0.n.intra = variants{v,3};
    s0.n.post  = variants{v,4};
    fprintf('\n################ PAM: %s (variant "%s") ################\n', name, variants{v,2});

    for testCond = [0, 1]
        label = "postop"; if testCond == 1, label = "intraop"; end
        sT = definemdlfm(setfield(s0, 'test', testCond)); %#ok<SFLD>
        [d, PAMload, ov] = loadpamdata(sT);

        % loadpamdata's 2nd output is the RAW (n_rows x n_pred x n_diam) stack,
        % not the diameter-weighted predictor. Reproduce run_all.m:136-143 --
        % interpolate across the diameter grid, reshape, then apply the Firmin
        % axon-diameter histogram to get one weighted PAM value per row.
        [PAM, sT] = interpPAMdata(PAMload, sT);
        PAM = reshape(PAM, [], sT.pamdata.nrun)';
        wPAM = ApplyDiamWeightPAM(PAM, sT);

        % Restrict postop rows to the reference cohort so both variants score
        % the same trajectories (no-op for the homogeneous variant).
        kD = string(d.Code) + "|" + string(d.Side) + "|" + string(d.Contact);
        kO = string(ov.Code) + "|" + string(ov.Side) + "|" + string(ov.Contact);
        keepD = (d.cond == 0) | ismember(kD, refKey);
        keepO = (ov.cond == 0) | ismember(kO, refKey);
        if sum(~keepD) > 0
            fprintf('  restricting postop: dropped %d flat rows, %d trajectories\n', ...
                sum(~keepD), sum(~keepO));
        end
        d = d(keepD, :); wPAM = wPAM(keepD, :); ov = ov(keepO, :);

        [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);
        [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
        fprintf('  %-12s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  n=%d\n', ...
            name, label, st.AUC, st.R2*100, st.MAE, st.n);
        key = matlab.lang.makeValidName(sprintf('%s_%s', name, label));
        R.(key).stats = st;
        if testCond == 0
            try
                rk = topBottomAccuracy_new(ovOut, '1', 1);
                rr = rk(strcmp(rk.contactMode,'dir_level') & strcmp(rk.mode,'bottom'), :);
                fprintf('  %-12s ranking: dir_level/bottom = %.1f%% (chance %.1f%%, p=%.3g)\n', ...
                    name, rr.acc_pct, rr.chance_pct, rr.pval);
                R.(key).ranking = rk;
            catch ME
                fprintf('  WARN ranking failed (%s): %s\n', key, ME.message);
            end
        end
        save(fullfile(repoRoot, 'supp_pam_vcm_compare_results.mat'), 'R');
    end
end
save(fullfile(repoRoot, 'supp_pam_vcm_compare_results.mat'), 'R');
fprintf('\n==== PAM VCM comparison complete ====\n');
