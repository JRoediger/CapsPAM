% supp_pam_postop_vcm_internal.m   -- INTERNAL ANALYSIS, not manuscript-facing
%
% Postop-only PAM models (settings.train=0 / settings.test=0: trained and
% evaluated on postop alone) for the three volume-conductor models:
%
%   homogeneous : PostOP_PA_CC4_GM_homogeneous_*  (GM conductivity, CC4, no segmentation)
%   spm         : PostOP_PA_CC4_comb_*            (SPM segmentation = the published data)
%   synthseg    : PostOP_PA_CC4_SynthSeg_*        (SynthSeg segmentation, converted
%                                                  by supp_convert_synthseg_postop_pam.m)
%
% Invoke with the VCM preset in the caller, e.g.
%   matlab -batch "VCM='synthseg'; run('scripts/supp_pam_postop_vcm_internal.m')"
%
% Random effects: with a single condition in the data, (cond|hemID) is not
% estimable and definemdlfm correctly drops the cond* fixed-effect prefix too.
% Both fixed effects and (1|hemID) -- the single-condition analogue -- are run,
% since the historical postop-only numbers (39.13% / 46.00%) are fixed-effects
% and the decided primary configuration is mixed.
%
% Intraop tables are loaded by loadpamdata but excluded from training by
% train=0, so the intraop variant is irrelevant here and stays '_comb_'.

clearvars -except VCM; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

if ~exist('VCM', 'var'), VCM = 'homogeneous'; end
switch lower(VCM)
    case 'homogeneous', postTag = '_GM_homogeneous_'; nPost = 2464;
    case 'spm',         postTag = '_comb_';           nPost = 2576;
    case 'synthseg',    postTag = '_SynthSeg_';       nPost = 2464;
    otherwise, error('unknown VCM "%s"', VCM);
end
fprintf('################ postop-only PAM, VCM = %s (PostOP_PA_CC4%s*) ################\n', VCM, postTag);

DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';
base = struct();
base.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4; base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run = 2:10; base.pamdata.interp = 'linear';
base.pamdata.variant = '_comb_';       % intraop (excluded from training)
base.pamdata.variantPost = postTag;    % postop  (the VCM under test)
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.truncate = false; base.useemg = false;
base.train = 0; base.test = 0;
base.n.intra = 5054; base.n.post = nPost;
base.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

R = struct();
for re = ["none", "1|hemID"]
    s0 = base; s0.randomEffects = char(re);
    sT = definemdlfm(s0);
    fprintf('\n--- random effects: %s ---\n  formula: %s\n', re, sT.fm);
    [d, PAMload, ov] = loadpamdata(sT);
    [PAM, sT] = interpPAMdata(PAMload, sT);
    PAM = reshape(PAM, [], sT.pamdata.nrun)';
    wPAM = ApplyDiamWeightPAM(PAM, sT);

    [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);
    [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
    fprintf('  AUC=%.3f  COD=%6.2f%%  MAE=%.3f  Pearson r=%.3f  n=%d\n', ...
        st.AUC, st.R2*100, st.MAE, st.PearR, st.n);
    if isfield(st,'MAE_Amplitude')
        fprintf('  amplitude-baseline MAE=%.3f (signrank p=%.3g)\n', st.MAE_Amplitude, st.pMAE_Amplitude);
    end
    key = matlab.lang.makeValidName(sprintf('%s_%s', VCM, re));
    R.(key).stats = st;
    try
        rk = topBottomAccuracy_new(ovOut, '1', 1);
        R.(key).ranking = rk;
        for cm = ["dir_level","level","dir","all"]
            for md = ["top","bottom"]
                rr = rk(strcmp(rk.contactMode,cm) & strcmp(rk.mode,md), :);
                if ~isempty(rr)
                    fprintf('  rank %-9s %-6s : %5.1f%% (chance %4.1f%%, p=%.3g)\n', cm, md, rr.acc_pct, rr.chance_pct, rr.pval);
                end
            end
        end
    catch ME
        fprintf('  WARN ranking failed: %s\n', ME.message);
    end
    save(fullfile(repoRoot, sprintf('supp_pam_postop_vcm_%s.mat', VCM)), 'R');
end
fprintf('\n==== postop-only PAM (%s) complete ====\n', VCM);
