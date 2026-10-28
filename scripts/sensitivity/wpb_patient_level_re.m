% wpb_patient_level_re.m
%
% Sensitivity analysis for R2-4: does adding a PATIENT-level random intercept
% on top of the electrode-level structure change anything?
%
% R2-4 asks that "the statistical inference should account for clustering at
% the patient or stimulation-site level". The primary model clusters at the
% hemisphere (implanted electrode), which is neither of those two levels
% literally, so this script refits the primary model with an additional
% (1|Code) term and reports every headline metric side by side.
%
%   Primary     ClinAny ~ cond*(Amplitude + PC1..4) + (cond|hemID)
%   Sensitivity ClinAny ~ cond*(Amplitude + PC1..4) + (1|Code) + (cond|hemID)
%
% Everything else matches run_all.m exactly: train=2 pooled, LOOCV by patient,
% applypca/ncomp=4, non-truncated outcome, marginalizeRE default (true).
%
% Reports, for both cohorts and both models: AUC, COD, MAE, the full eight-row
% contact-ranking table, fixed-effect coefficients, random-effect variance
% components, and the back-projected CST segment coefficients with CIs.
%
% Invoke: matlab -batch "run('scripts/wpb_patient_level_re.m')"

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
base = struct();
base.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
base.pamdata.CC=4; base.pamdata.Diam_load=2:10; base.pamdata.Diam_run=2:10;
base.pamdata.interp='linear';
base.threshintp=true; base.threshcorrect=true;
base.applypca=true;  base.ncomp=4;
base.SEtype={"Kapsel","(Kapsel)"};
base.truncate=false; base.useemg=false;
base.train=2; base.n.intra=5054; base.n.post=2576;
base.mdl.predictor=[{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d',i), 1:10, 'UniformOutput', false)];

specs = { 'primary',     'cond|hemID'; ...
          'patientlevel', {{'1|Code','cond|hemID'}} };

R = struct();
for sp = 1:size(specs,1)
    tag = specs{sp,1};
    re  = specs{sp,2}; if iscell(re), re = re{1}; end
    for testCond = [0 1]
        label = "postop"; if testCond==1, label = "intraop"; end
        wantCond = 1;     if testCond==1, wantCond = 0; end

        s = base; s.randomEffects = re; s.test = testCond;
        s = definemdlfm(s);
        if sp==1 && testCond==0, fprintf('\nPRIMARY     fm: %s\n', s.fm); end
        if sp==2 && testCond==0, fprintf('SENSITIVITY fm: %s\n\n', s.fm); end

        [d, PAMload, ov] = loadpamdata(s);
        [PAM, s] = interpPAMdata(PAMload, s);
        PAM = reshape(PAM, [], s.pamdata.nrun)';
        wPAM = ApplyDiamWeightPAM(PAM, s);

        [d, ov, glme, pcainfo] = run_looAnalysis(d, ov, s, wPAM);
        [st, ~, ov] = mdl_stats(d, ov, s);
        res = topBottomAccuracy_new(ov, '1', 1);

        k = sprintf('%s_%s', tag, label);
        R.(k).fm = s.fm; R.(k).stats = st; R.(k).rank = res;
        R.(k).coef = glme.Coefficients;
        [psi, ~, ~] = covarianceParameters(glme);
        R.(k).psi = psi;
        if testCond == 0      % back-projection is defined on the postop leg
            [bt, ~, ci, ~] = backproject_glme_cond(glme, pcainfo.coeff, 1);
            R.(k).bt = bt; R.(k).ci = ci;
        end
        fprintf('%-26s AUC %.4f  COD %6.2f%%  MAE %.4f\n', k, st.AUC, st.R2*100, st.MAE);
    end
end

%% ---------------- report ----------------
fprintf('\n\n================= HEADLINE METRICS =================\n');
fprintf('%-10s %-8s | %-22s | %-22s\n','cohort','metric','primary (cond|hemID)','+ (1|Code)');
for coh = ["postop","intraop"]
    a = R.(sprintf('primary_%s', coh)).stats;
    b = R.(sprintf('patientlevel_%s', coh)).stats;
    fprintf('%-10s %-8s | %22.4f | %22.4f\n', coh, 'AUC', a.AUC,   b.AUC);
    fprintf('%-10s %-8s | %21.2f%% | %21.2f%%\n', coh, 'COD',  a.R2*100, b.R2*100);
    fprintf('%-10s %-8s | %22.4f | %22.4f\n', coh, 'MAE', a.MAE,   b.MAE);
end

fprintf('\n================= CONTACT RANKING (postop) =================\n');
a = R.primary_postop.rank; b = R.patientlevel_postop.rank;
fprintf('%-12s %-8s | %-26s | %-26s\n','contactMode','mode','primary acc%% [CI] p','+(1|Code) acc%% [CI] p');
for i = 1:height(a)
    fprintf('%-12s %-8s | %6.1f [%4.1f,%4.1f] p=%7.5f | %6.1f [%4.1f,%4.1f] p=%7.5f\n', ...
        a.contactMode(i), a.mode(i), ...
        a.acc_pct(i), a.acc_ci_lo(i), a.acc_ci_hi(i), a.pval(i), ...
        b.acc_pct(i), b.acc_ci_lo(i), b.acc_ci_hi(i), b.pval(i));
end

fprintf('\n================= FIXED-EFFECT COEFFICIENTS (postop fit) =================\n');
Ca = R.primary_postop.coef; Cb = R.patientlevel_postop.coef;
fprintf('%-18s | %>s\n','term','primary est (SE) p        |  +(1|Code) est (SE) p');
for i = 1:numel(Ca.Name)
    fprintf('%-18s | %+8.4f (%6.4f) p=%-9.3g | %+8.4f (%6.4f) p=%.3g\n', ...
        Ca.Name{i}, Ca.Estimate(i), Ca.SE(i), Ca.pValue(i), ...
        Cb.Estimate(i), Cb.SE(i), Cb.pValue(i));
end

fprintf('\n================= RANDOM-EFFECT VARIANCE COMPONENTS (postop fit) =================\n');
for tag = ["primary","patientlevel"]
    psi = R.(sprintf('%s_postop', tag)).psi;
    fprintf('-- %s --\n', tag);
    for g = 1:numel(psi)
        P = psi{g};
        fprintf('   group %d: %s\n', g, mat2str(round(P,4)));
        if size(P,1) == 2
            sdI = sqrt(P(1,1)); sdP = sqrt(P(1,1)+2*P(1,2)+P(2,2));
            cvv = P(1,1)+P(1,2);
            fprintf('     SD intraop %.3f | SD postop %.3f | corr %+.3f\n', ...
                sdI, sdP, cvv/(sdI*sdP));
        else
            fprintf('     SD %.3f\n', sqrt(P(1,1)));
        end
    end
end

fprintf('\n================= BACK-PROJECTED CST COEFFICIENTS (postop) =================\n');
roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
ba = R.primary_postop; bb = R.patientlevel_postop;
fprintf('%-5s | %-26s | %-26s\n','seg','primary [95%% CI]','+(1|Code) [95%% CI]');
for j = 1:10
    fprintf('%-5s | %+7.4f [%+6.3f,%+6.3f] | %+7.4f [%+6.3f,%+6.3f]\n', roman{j}, ...
        ba.bt(j), ba.ci(j,1), ba.ci(j,2), bb.bt(j), bb.ci(j,1), bb.ci(j,2));
end
[~, pa] = max(abs(flipud(ba.bt))); [~, pb] = max(abs(flipud(bb.bt)));
fprintf('peak segment: primary %d | +(1|Code) %d\n', pa, pb);

save(fullfile(ckDir,'supp_wpb_patient_level_re_results.mat'), 'R');
fprintf('\n==== done; saved supp_wpb_patient_level_re_results.mat ====\n');
