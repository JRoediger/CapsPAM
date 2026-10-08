% supp_ablation_m0_m5.m
%
% The two ablation rungs Reviewer 1 named that had never been fitted
% ("amplitude-only, distance-to-PLIC, and total-tract-activation models"):
%
%   M0  amplitude only                  ClinAny ~ cond*Amplitude
%   M5  total PLIC activation, scalar    ClinAny ~ cond*Amplitude + cond*CSTtotal
%
% M5 uses the DIAMETER-WEIGHTED total (mean of wPAM across the 10 segments),
% so that M5 -> M6 changes only the segment count (10 -> 1) and therefore
% isolates spatial resolution cleanly. The unweighted variant (the plan's M4)
% is deliberately not run: neither reviewer asked about the axon-diameter
% distribution, and an unweighted total vs. M6 would confound two changes at
% once (losing spatial detail AND losing diameter weighting).
% Sum vs. mean across segments is immaterial -- they differ by a constant
% factor, which a linear predictor absorbs into its coefficient.
%
% Basis: published SPM PAM data ('_comb_'), train=2 pooled, (cond|hemID),
% evaluated on postop (test=0) and intraop (test=1) -- identical to
% supp_pam_vcm_compare.m's published rung, so M6 is directly comparable.
%
% Implementation note: run_looAnalysis unconditionally calls applypcaonpam and
% writes PCAtract_1..ncomp into the tables. Both models here are fitted on raw
% columns (applypca=false for M5, npred=1 for M0), so definemdlfm leaves those
% terms out of the formula and the PCA output is simply unused. The full
% 10-column wPAM is still passed in so that call succeeds unchanged.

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
base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.truncate = false; base.useemg = false;
base.randomEffects = 'cond|hemID';
base.train = 2;
base.n.intra = 5054; base.n.post = 2576;

rungs = { ...
  'M0_amplitude_only',  {'Amplitude'},              false; ...
  'M5_total_activation',{'Amplitude','CSTtotal'},   false};

R = struct();
for r = 1:size(rungs,1)
    name = rungs{r,1};
    fprintf('\n################ %s ################\n', name);
    for testCond = [0, 1]
        label = "postop"; if testCond == 1, label = "intraop"; end
        % Load with the FULL predictor list: loadpamdata sizes its PAM array
        % from settings.mdl.predictor and reads a column per entry, so a
        % restricted list starves interpPAMdata's diameter interpolation.
        % The formula is restricted afterwards instead.
        sLoad = base;
        sLoad.applypca = true;
        sLoad.test = testCond;
        sLoad.mdl.predictor = [{'Amplitude'}, ...
            arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
        sLoad = definemdlfm(sLoad);

        [d, PAMload, ov] = loadpamdata(sLoad);
        [PAM, sLoad] = interpPAMdata(PAMload, sLoad);
        PAM = reshape(PAM, [], sLoad.pamdata.nrun)';
        wPAM = ApplyDiamWeightPAM(PAM, sLoad);

        % Diameter-weighted total activation: collapse the 10 segments to one
        % scalar per row, and to its trajectory mean in the overview table.
        total = mean(wPAM, 2);
        d.CSTtotal  = total;
        ov.CSTtotal = mean(reshape(total, 14, []))';

        % Now restrict the formula to this rung's predictors.
        sT = sLoad;
        sT.mdl.predictor = rungs{r,2};
        sT.applypca = rungs{r,3};
        sT = definemdlfm(sT);
        fprintf('  formula: %s\n', sT.fm);

        [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);
        [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
        fprintf('  %-20s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  r=%.3f  n=%d\n', ...
            name, label, st.AUC, st.R2*100, st.MAE, st.PearR, st.n);
        if isfield(st,'MAE_Amplitude')
            fprintf('  %-20s           amplitude-baseline MAE=%.3f (p=%.3g)\n', '', st.MAE_Amplitude, st.pMAE_Amplitude);
        end
        key = matlab.lang.makeValidName(sprintf('%s_%s', name, label));
        R.(key).stats = st;
        if testCond == 0
            try
                rk = topBottomAccuracy_new(ovOut, '1', 1);
                R.(key).ranking = rk;
                for cm = ["dir_level","level"]
                    for md = ["top","bottom"]
                        rr = rk(strcmp(rk.contactMode,cm) & strcmp(rk.mode,md), :);
                        if ~isempty(rr)
                            fprintf('  rank %-9s %-6s : %5.1f%% (chance %4.1f%%, p=%.3g)\n', ...
                                cm, md, rr.acc_pct, rr.chance_pct, rr.pval);
                        end
                    end
                end
            catch ME
                fprintf('  WARN ranking failed: %s\n', ME.message);
            end
        end
        save(fullfile(repoRoot, 'supp_ablation_m0_m5_results.mat'), 'R');
    end
end
fprintf('\n==== M0 / M5 ablation rungs complete ====\n');
