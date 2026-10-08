% Is hemisphere the right clustering unit? Decompose the variance of the
% OBSERVED motor thresholds into between-patient and between-hemisphere-
% within-patient components, per cohort. If the patient-level component is
% small, hemispheres are close to exchangeable and resampling 22 hemispheres
% (postop) / ~84 (intraop) instead of 11 / 42 patients is defensible.
clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
Sc = load(fullfile(repoRoot,'supp_distance_tipcorrected_features.mat'));
ov = Sc.ovComb;
for cohort = [1 0]
    nm = 'postop'; if cohort==0, nm = 'intraop'; end
    T = ov(ov.cond==cohort & ~isnan(ov.ClinAny), :);
    T.Code  = categorical(string(T.Code));
    T.hemID = categorical(string(T.Code) + "_" + string(T.Side));
    lme = fitlme(T, 'ClinAny ~ 1 + (1|Code) + (1|hemID)');
    [psi, ~, st] = covarianceParameters(lme);
    vPat = psi{1}(1); vHem = psi{2}(1); vRes = lme.MSE;
    tot = vPat + vHem + vRes;
    fprintf('\n=== %s: %d trajectories, %d patients, %d hemispheres\n', ...
        nm, height(T), numel(categories(removecats(T.Code))), numel(categories(removecats(T.hemID))));
    fprintf('  between-PATIENT      var = %.4f  (%4.1f%% of total)\n', vPat, 100*vPat/tot);
    fprintf('  between-HEMI|patient var = %.4f  (%4.1f%% of total)\n', vHem, 100*vHem/tot);
    fprintf('  residual (contacts)  var = %.4f  (%4.1f%% of total)\n', vRes, 100*vRes/tot);
    fprintf('  ICC patient = %.3f   ICC hemisphere(incl. patient) = %.3f\n', ...
        vPat/tot, (vPat+vHem)/tot);
    try
        fprintf('  95%% CI on patient-level SD: [%.4f %.4f]\n', st{1,5}, st{1,6});
    catch
        disp(st(1,:));
    end
end
