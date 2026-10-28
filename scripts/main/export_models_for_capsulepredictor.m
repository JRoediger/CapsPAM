% export_models_for_capsulepredictor.m
%
% Fits the four full-data, postop-applicable models of the ablation ladder
% (Methods 4.9, Suppl. Table 2a: ten-segment PAM, VTA at 200 V/m, mean
% per-fibre peak electric field, Euclidean distance) and writes each one in
% the compact schema consumed by CapsulePredictor 0.2:
%
%   models/pam.mat, models/vta.mat, models/efield.mat, models/distance.mat
%
% Every model is the FINAL full-data fit of the paper's pipeline (train=2,
% both cohorts, PCA with 4 components fitted on all rows, GLME with
% (cond|hemID) random effects, Laplace), i.e. the same code path that
% produces trained_model.mat in run_all.m, with only the ten predictors
% exchanged. No LOOCV folds are run here.
%
% Schema per file (CapsulePredictor interface contract, 28 Oct 2026):
%   feature_set, glme_coef, glme_coef_names, glme_cov, re_cov, re_cov_names,
%   marginalizeRE, marginalize_method, pca_coeff, pca_mu, feature_recipe,
%   metadata, golden  (+ cal_lm_coef in pam.mat only; optional, thresholds)
%   golden is a 1 x 8 struct array (feat 1x10 natural order, amplitude, prob,
%   ci_low, ci_up; plus eta, se, cond) as the self-test expects. Set-level
%   test material (feature fixtures, marginalised predict() bounds) is in the
%   extra top-level field `fixtures`. A SHA256SUMS sidecar lists the file
%   hashes (the provenance column ModelHash is the SHA-256 of the file bytes).
%
% Conventions carried into the files:
%   * pca_coeff / pca_mu are in CapsPAM's CSTd_1..CSTd_10 order, exactly as
%     in trained_model.mat. CapsulePredictor's feature engines deliver the
%     natural connectome order Seg_I..Seg_X (CSTd_k == Seg_(11-k)); the
%     flip lives in predict_capsule.m, unchanged from CapsulePredictor 1.x.
%     feature_recipe.segment_order documents this.
%   * Probabilities are population-averaged over the (cond|hemID) random
%     effect by 40-node Gauss-Hermite quadrature (run_looAnalysis /
%     predict_core). Confidence bounds are transformed the same way.
%   * The link-scale CI quantile is whatever reproduces MATLAB's
%     predict(glme, ..., 'Conditional', false) on the golden rows: t with
%     the residual degrees of freedom (default DFMethod) or z. The script
%     tests both and records the match in metadata.ci_quantile.
%
% Verification performed before anything is written:
%   [V1] pam export == trained_model.mat, field by field
%   [V2] for all four sets: predict_core on the compact model reproduces
%        predict(glme,...) + marginalisation on every training row
%   [V3] golden rows: predict_core == reference path (bit-level)
%   [V4] CI convention identified (t or z) with max deviation reported
%
% Inputs (all in the repo root, gitignored, produced earlier in the revision):
%   supp_distance_tipcorrected_features.mat     (distance_tip_correction_features.m)
%   supp_vta_fibermax_spm_intraop.mat           (vta_intraop_features_allvcm.m)
%   supp_vta_fibermax_spm_postop_reextract.mat  (vta_postop_features_allvcm.m)
%   supptable2_ablation.csv (optional; paper metrics copied into metadata)
%   trained_model.mat                           (run_all.m)
%
% Optional: set CP_MODELS_DIR before running to also copy the four files
% into CapsulePredictor's reference_data/models/.
%
% Usage:  matlab -batch "run('scripts/main/export_models_for_capsulepredictor.m')"

clearvars -except CP_MODELS_DIR; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
outDir = fullfile(repoRoot, 'models');
if ~isfolder(outDir), mkdir(outDir); end

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
REF_MA     = 1.0;      % reference current of the postop/intraop field caches [mA]
VTA_THRESH = 200;      % V/m
AMPS       = 0.5:0.5:7;
NGH        = 40;
ALPHA      = 0.05;
TOL_BIT    = 1e-12;    % "bit-level" bar for identical code paths
TOL_CI     = 1e-9;     % link-scale agreement with predict()'s own CI

%% 1. Settings and data, verbatim from run_all.m
settings = struct();
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10; settings.pamdata.Diam_run = 2:10;
settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true;
settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false; settings.useemg = false;
settings.randomEffects = 'cond|hemID'; settings.marginalizeRE = true;
settings.train = 2;
settings.n.intra = 5054; settings.n.post = 2576;
settings.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
s = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>

[d, PAMload, ov] = loadpamdata(s);
[PAM, s] = interpPAMdata(PAMload, s);
PAM = reshape(PAM, [], s.pamdata.nrun)';
[wPAM, fibdist] = ApplyDiamWeightPAM(PAM, s);
nTraj = height(ov);
assert(height(d) == 14 * nTraj, 'flat table is not 14 rows per trajectory');
fprintf('Training table: %d rows, %d trajectories (%d intraop, %d postop)\n', ...
    height(d), nTraj, sum(ov.cond == 0), sum(ov.cond == 1));

%% 2. Alternative ten-segment features (as in ablation_capture_preds.m)
Sc = load(fullfile(ckDir, 'supp_distance_tipcorrected_features.mat'));
assert(height(Sc.ovComb) == nTraj && height(Sc.dataComb) == height(d), 'scaffold size differs from loadpamdata');
kA = lower(string(ov.Code)) + "|" + lower(string(ov.Side)) + "|" + lower(string(ov.Contact));
kB = lower(string(Sc.ovComb.Code)) + "|" + lower(string(Sc.ovComb.Side)) + "|" + lower(string(Sc.ovComb.Contact));
assert(all(kA == kB), 'row order differs between loadpamdata and the distance scaffold');
distFeat = table2array(Sc.dataComb(:, Sc.distSegCols));          % [mm], CSTd order

Si = load(fullfile(ckDir, 'supp_vta_fibermax_spm_intraop.mat'));
Sp = load(fullfile(ckDir, 'supp_vta_fibermax_spm_postop_reextract.mat'));
nI = sum(ov.cond == 0);
fm = cell(nTraj, 1); fm(1:nI) = Si.fiberMaxAll(1:nI); fm(nI+1:nTraj) = Sp.fiberMaxAll(nI+1:nTraj);
assert(all(~cellfun(@isempty, fm)), 'fiber_max missing for %d trajectories', sum(cellfun(@isempty, fm)));
vtaF = nan(height(d), 10); fldF = nan(height(d), 10);
for i = 1:nTraj
    v = fm{i};                                   % [10 x 100] V/m at REF_MA, CSTd order
    rows = (i-1)*14 + (1:14);
    for a = 1:14
        sc = AMPS(a) / REF_MA;
        vtaF(rows(a), :) = 100 * mean(v*sc >= VTA_THRESH, 2)';
        fldF(rows(a), :) = mean(v*sc, 2)';
    end
end
assert(~any(isnan(distFeat(:))) && ~any(isnan(vtaF(:))) && ~any(isnan(fldF(:))), 'NaN in feature matrices');

%% 3. Feature-set definitions
sets = struct( ...
    'name',    {'pam', 'vta', 'efield', 'distance'}, ...
    'F',       {wPAM, vtaF, fldF, distFeat}, ...
    'label',   {'Ten-segment PAM', 'Ten-segment VTA', 'Ten-segment electric field', 'Ten-segment distance'}, ...
    'unit',    {'percent', 'percent', 'V/m', 'mm'}, ...
    'aggregation', { ...
        ['Firmin-weighted percent of activated fibres per segment: OSS-DBS pPAM at 9 diameters (2..10 um), ' ...
         'damaged-corrected survived activation, weighted by the Firmin 2014 CST diameter histogram (ApplyDiamWeightPAM).'], ...
        ['Percent of the 100 fibres per segment whose per-fibre peak field magnitude at the row amplitude is >= 200 V/m. ' ...
         'fiber_max is sampled at the 1.0 mA reference solve (nearest voxel, in-window points only, 0 if none) and scaled ' ...
         'linearly: feat = 100*mean(fiber_max*A/1.0 >= 200, 2).'], ...
        ['Mean over the 100 fibres per segment of the per-fibre peak field magnitude at the row amplitude: ' ...
         'feat = mean(fiber_max*A/1.0, 2) [V/m]. fiber_max from the 1.0 mA reference solve (Lead-DBS caps components at ' ...
         '1000 V/m before int16 storage; scaling after the cap matches training).'], ...
        ['Minimum Euclidean distance from the contact centre (reco.scrf.coords_mm, pre-brainshift native space) to any ' ...
         'point of the native-space segment streamlines [mm]. Single cathode only.']});
paperCsv = fullfile(repoRoot, 'results', 'supptable2_ablation', 'supptable2_ablation.csv');

%% 4. Fit, build, verify, write
tm = load(fullfile(repoRoot, 'models', 'trained_model.mat'));
[gitStatus, gitHash] = system(['git -C "', repoRoot, '" rev-parse HEAD']);
gitHash = regexprep(strtrim(gitHash), '[^0-9a-f]', '');
if gitStatus ~= 0 || numel(gitHash) ~= 40, gitHash = 'unknown'; end
report = struct();

for k = 1:numel(sets)
    name = sets(k).name; F = sets(k).F;
    fprintf('\n==== %s ====\n', name);

    % 4a. Final full-data fit (mirrors the block after the LOOCV loop in run_looAnalysis)
    sF = s;
    sF.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d', i), 1:10, 'UniformOutput', false)];
    sF = definemdlfm(sF);                       % same formula string for every set
    assert(strcmp(sF.fm, s.fm), 'formula differs: %s', sF.fm);
    [scores, pcainfo] = applypcaonpam(F, sF);   % PCA on ALL rows
    dF = d;
    for ni = 1:sF.ncomp, dF.(sprintf('PCAtract_%d', ni)) = scores(:, ni); end
    train = dF(dF.cond ~= sF.train, :);
    warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
    glme = fitglme(train, sF.fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
    warning('on', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');

    % 4b. Compact model
    m = struct();
    m.feature_set        = name;
    m.glme_coef          = glme.Coefficients.Estimate(:);
    m.glme_coef_names    = glme.CoefficientNames(:);
    m.glme_cov           = glme.CoefficientCovariance;
    [psi, ~, st]         = covarianceParameters(glme);
    assert(isscalar(psi) && isequal(size(psi{1}), [2 2]), 'expected one 2x2 random-effects block');
    assert(strcmp(st{1}.Name1{1}, '(Intercept)') && strcmp(st{1}.Name2{end}, 'cond'), 'unexpected RE column order');
    m.re_cov             = psi{1};
    m.re_cov_names       = {'(Intercept)'; 'cond'};
    m.marginalizeRE      = true;
    m.marginalize_method = sprintf('gauss-hermite-%d', NGH);
    m.pca_coeff          = pcainfo.coeff;        % 10 x 4, CSTd order
    m.pca_mu             = pcainfo.mu;           % 1 x 10, CSTd order
    if strcmp(name, 'pam')
        % threshold calibration as in run_all.m section 7 (optional; not used by 2.0 output)
        train.yhat   = predict(glme, train, 'Conditional', 0);
        thresh_raw   = getinterpresults(100, glme, train, 0.5);
        thresh_truth = train.ClinDouble(1:14:end);
        valid        = ~isnan(thresh_raw) & ~isnan(thresh_truth);
        cal_lm       = fitlm(thresh_raw(valid), thresh_truth(valid));
        m.cal_lm_coef = cal_lm.Coefficients.Estimate(:);
    end
    m.feature_recipe = struct( ...
        'n_features',        10, ...
        'segment_order',     ['pca_coeff/pca_mu rows are CSTd_1..CSTd_10 (CapsPAM). CSTd_k == Seg_(11-k) of ' ...
                              'PLIC_Sahin2026. Engines return Seg_I..Seg_X; predict_capsule flips.'], ...
        'aggregation',       sets(k).aggregation, ...
        'units',             sets(k).unit, ...
        'threshold_Vm',      VTA_THRESH * strcmp(name, 'vta'), ...
        'reference_mA',      REF_MA, ...
        'cond_pinned',       1, ...
        'amplitude_unit',    'mA', ...
        'pca_components',    sF.ncomp, ...
        'pca_note',          'MATLAB pca() on raw unscaled features, centred by pca_mu; scores = (feat - pca_mu) * pca_coeff', ...
        'firmin_weights',    fibdist(:)', ...
        'diameters_um',      s.pamdata.Diam_run, ...
        'tissue_model',      'SPM unified segmentation, Cole-Cole 4, electrode removed, encapsulation none', ...
        'connectome',        'PLIC_Sahin2026 (10 segments x 100 fibres per side)');
    m.metadata = struct( ...
        'model_version',      '2.0', ...
        'capspam_commit',     gitHash, ...
        'export_script',      'scripts/main/export_models_for_capsulepredictor.m', ...
        'export_date',        char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), ...
        'matlab_version',     version, ...
        'formula',            sF.fm, ...
        'fit_method',         'Laplace', ...
        'n_obs',              glme.NumObservations, ...
        'residual_df',        glme.DFE, ...
        'n_fixed_effects',    numel(m.glme_coef), ...
        'training_n_intraop', sum(ov.cond == 0), ...
        'training_n_postop',  sum(ov.cond == 1), ...
        'training_patients',  numel(unique(ov.Code)), ...
        'cohort',             'Charite Berlin', ...
        'license',            'PolyForm-Noncommercial-1.0.0', ...
        'paper',              'Roediger et al. 2026, npj Digital Medicine (revision), Methods 4.7/4.9, Suppl. Table 2a', ...
        'ci_alpha',           ALPHA, ...
        'ci_quantile',        '', ...          % filled below ('t' or 'z')
        'note',               'Compact form, no embedded training data.');
    m.metadata.paper_metrics_postop  = local_paper_metrics(paperCsv, sets(k).label, 'postop');
    m.metadata.paper_metrics_intraop = local_paper_metrics(paperCsv, sets(k).label, 'intraop');

    % 4c. Golden rows: feature percentiles of the postop training rows (not patient rows)
    Fpost = F(d.cond == 1, :);
    pct   = [5 20 35 50 65 80 95];
    featC = [prctile(Fpost, pct, 1); mean(Fpost, 1)];          % 8 x 10, CSTd order
    ampG  = [1 2 3 4 5 6 7 2.5]';
    tbl   = table(ampG, ones(8, 1), 'VariableNames', {'Amplitude', 'cond'});
    tbl.hemID = categorical(repmat({'golden'}, 8, 1));           % unseen group, as a held-out patient
    pcG   = bsxfun(@minus, featC, m.pca_mu) * m.pca_coeff;
    for ni = 1:sF.ncomp, tbl.(sprintf('PCAtract_%d', ni)) = pcG(:, ni); end
    [p0, ci0] = predict(glme, tbl, 'Conditional', false);
    X    = local_design(m.glme_coef_names, 1, ampG, pcG);
    eta  = X * m.glme_coef;
    se   = sqrt(sum((X * m.glme_cov) .* X, 2));
    % predict() returns probabilities; rows with |eta| > ~37 saturate to 0/1
    % in double precision, so the comparison is made in probability space
    % and the link-scale checks below use non-saturated rows only.
    assert(max(abs(1 ./ (1 + exp(-eta)) - p0)) < 1e-12, 'design matrix does not reproduce predict()');
    sat = 1e-6;
    ok  = p0 > sat & p0 < 1 - sat & ci0(:, 1) > sat & ci0(:, 2) < 1 - sat;
    fprintf('golden rows: %d/%d non-saturated (used for the link-scale CI check)\n', sum(ok), numel(ok));
    assert(sum(ok) >= 3, 'too few non-saturated golden rows for the CI check');
    % [V4] which quantile does predict() use on the link scale?
    qt = tinv(1 - ALPHA/2, glme.DFE); qz = norminv(1 - ALPHA/2);
    devT = max(abs(local_logit(ci0(ok, 2)) - (eta(ok) + qt*se(ok))));
    devZ = max(abs(local_logit(ci0(ok, 2)) - (eta(ok) + qz*se(ok))));
    if devT <= devZ, m.metadata.ci_quantile = 't'; q = qt; else, m.metadata.ci_quantile = 'z'; q = qz; end
    fprintf('[V4] CI quantile: t-dev %.2e, z-dev %.2e -> using ''%s''\n', devT, devZ, m.metadata.ci_quantile);
    assert(min(devT, devZ) < TOL_CI, 'neither t nor z reproduces predict()''s CI');
    v = m.re_cov(1,1) + 2*m.re_cov(1,2) + m.re_cov(2,2);          % cond = 1
    featN  = fliplr(featC);                                          % natural order for CapsulePredictor
    probG  = local_gh(eta, v, NGH);
    cloG   = local_gh(eta - q*se, v, NGH);
    cupG   = local_gh(eta + q*se, v, NGH);
    g = repmat(struct('feat', [], 'amplitude', [], 'prob', [], 'ci_low', [], 'ci_up', [], 'eta', [], 'se', [], 'cond', 1), 1, 8);
    for r = 1:8
        g(r).feat = featN(r, :); g(r).amplitude = ampG(r); g(r).prob = probG(r);
        g(r).ci_low = cloG(r); g(r).ci_up = cupG(r); g(r).eta = eta(r); g(r).se = se(r); g(r).cond = 1;
    end
    m.golden = g;                                                    % 1 x 8 struct array (self-test contract)
    fx = struct();
    fx.segment_order = 'golden(r).feat is natural order: feat(1) = Seg_I ... feat(10) = Seg_X (feature-engine output)';
    fx.prob_re0 = p0;                                                % zero-random-effect, diagnostics only
    fx.ci_predict_marginalised = [local_gh(local_logit(ci0(:,1)), v, NGH), local_gh(local_logit(ci0(:,2)), v, NGH)];
    fx.feature_fixture = local_feature_fixture(name, s, REF_MA, VTA_THRESH);
    m.fixtures = fx;

    % [V3] predict_core (CapsPAM inference path) on the golden rows, row by row
    dev3 = 0;
    for r = 1:8
        pr = predict_core(featC(r, :), ampG(r), m, 1);
        dev3 = max(dev3, abs(pr - g(r).prob));
    end
    fprintf('[V3] predict_core vs golden prob: max |d| = %.2e\n', dev3);
    assert(dev3 <= TOL_BIT, 'golden rows not reproduced by predict_core');

    % [V2] every training row: compact model vs live glme + marginalisation
    pAll = predict(glme, dF, 'Conditional', false);
    vAll = m.re_cov(1,1) + 2*dF.cond*m.re_cov(1,2) + (dF.cond.^2)*m.re_cov(2,2);
    pRef = local_gh(local_logit(pAll), vAll, NGH);
    pCmp = nan(height(dF), 1);
    for i = 1:nTraj
        rows = (i-1)*14 + (1:14);
        pCmp(rows) = predict_core(F(rows, :), dF.Amplitude(rows), m, dF.cond(rows(1)));
    end
    dev2 = max(abs(pCmp - pRef));
    fprintf('[V2] predict_core vs predict()+GH on %d rows: max |d| = %.2e\n', height(dF), dev2);
    assert(dev2 < 1e-9, 'in-sample reproduction failed');

    % [V1] pam export must equal trained_model.mat
    if strcmp(name, 'pam')
        fields = {'glme_coef', 'glme_cov', 'pca_coeff', 'pca_mu', 're_cov', 'cal_lm_coef'};
        for f = fields
            dv = max(abs(m.(f{1})(:) - tm.(f{1})(:)));
            tag = ''; if dv == 0, tag = '(bit-identical)'; end
            fprintf('[V1] %-13s max |d| = %.2e %s\n', f{1}, dv, tag);
            assert(dv <= TOL_BIT, 'pam export differs from trained_model.mat in %s', f{1});
        end
        assert(isequal(m.glme_coef_names, tm.glme_coef_names(:)), 'coefficient names differ');
        assert(isequal(m.re_cov_names, tm.re_cov_names(:)), 're_cov_names differ');
    end

    % 4d. Write
    outFile = fullfile(outDir, [name '.mat']);
    save(outFile, '-struct', 'm');          % v7: readable by MATLAB >= 7 and scipy
    info = dir(outFile);
    fprintf('wrote %s (%d bytes)\n', outFile, info.bytes);
    report.(name) = struct('ci', m.metadata.ci_quantile, 'dev_golden', dev3, 'dev_insample', dev2, ...
        'n_obs', glme.NumObservations, 'df', glme.DFE);
end

%% 5. Summary and optional copy into CapsulePredictor
fprintf('\n==== export summary ====\n');
fprintf('%-9s %3s %12s %12s %7s %6s\n', 'set', 'ci', 'dev_golden', 'dev_insample', 'n_obs', 'df');
for k = 1:numel(sets)
    r = report.(sets(k).name);
    fprintf('%-9s %3s %12.2e %12.2e %7d %6d\n', sets(k).name, r.ci, r.dev_golden, r.dev_insample, r.n_obs, r.df);
end
% SHA-256 of the file bytes (what CapsulePredictor's provenance column ModelHash records)
fid = fopen(fullfile(outDir, 'SHA256SUMS'), 'w');
for k = 1:numel(sets)
    f = fullfile(outDir, [sets(k).name '.mat']);
    h = local_sha256(f);
    fprintf(fid, '%s  %s\n', h, [sets(k).name '.mat']);
    fprintf('sha256 %s  %s\n', h, [sets(k).name '.mat']);
end
fclose(fid);
if exist('CP_MODELS_DIR', 'var') && ~isempty(CP_MODELS_DIR)
    if ~isfolder(CP_MODELS_DIR), mkdir(CP_MODELS_DIR); end
    for k = 1:numel(sets)
        copyfile(fullfile(outDir, [sets(k).name '.mat']), fullfile(CP_MODELS_DIR, [sets(k).name '.mat']));
    end
    copyfile(fullfile(outDir, 'SHA256SUMS'), fullfile(CP_MODELS_DIR, 'SHA256SUMS'));
    fprintf('copied four model files + SHA256SUMS to %s\n', CP_MODELS_DIR);
end
fprintf('\n==== export complete ====\n');


%% ── Local helpers ─────────────────────────────────────────────────────────

function X = local_design(coef_names, cond, amplitude, pcs)
% Same construction as predict_core/build_design: columns in coefficient-name order.
n = numel(amplitude); p = numel(coef_names); X = ones(n, p);
for j = 1:p
    if strcmp(coef_names{j}, '(Intercept)'), continue; end
    parts = strsplit(coef_names{j}, ':');
    v = ones(n, 1);
    for t = 1:numel(parts)
        if strcmp(parts{t}, 'cond')
            v = v .* (double(cond) * ones(n, 1));
        elseif strcmp(parts{t}, 'Amplitude')
            v = v .* amplitude(:);
        elseif startsWith(parts{t}, 'PCAtract_')
            v = v .* pcs(:, str2double(parts{t}(10:end)));
        else
            error('unknown term %s', parts{t});
        end
    end
    X(:, j) = v;
end
end

function e = local_logit(p)
% Identical to run_looAnalysis/local_logit.
p = min(max(p, realmin), 1 - eps/2);
e = log(p ./ (1 - p));
e = max(min(e, 600), -600);
end

function p = local_gh(eta, v, n)
% Identical to run_looAnalysis/local_gh and predict_core/marginalise_eta.
i = 1:n-1; a = sqrt(i / 2); J = diag(a, 1) + diag(a, -1);
[V, D] = eig(J); [x, sidx] = sort(diag(D)); w = (V(1, sidx) .^ 2)' * sqrt(pi);
sd = sqrt(max(v, 0)); p = zeros(size(eta));
for k = 1:n
    p = p + (w(k) / sqrt(pi)) * (1 ./ (1 + exp(-(eta + sqrt(2) * sd .* x(k)))));
end
p = min(max(p, 0), 1);
end

function fx = local_feature_fixture(name, s, refmA, thr)
% Data-free fixtures with expectations computed by the CapsPAM reference
% functions, for CapsulePredictor's tests/test_features.m. All arrays are in
% CSTd order (the engines' tests flip to natural order themselves).
rs = RandStream('twister', 'Seed', 7);
fx = struct('name', name);
switch name
    case 'pam'
        perDiam = round(100 * rand(rs, 9, 10) .^ 2, 4);          % 9 diameters x 10 segments
        sp = s; sp.npred = 11; sp.namp = 1;
        [w, fd] = ApplyDiamWeightPAM(perDiam, sp);
        fx.perDiamPAM_cstd = perDiam; fx.diameters_um = s.pamdata.Diam_run;
        fx.expected_wPAM_cstd = w; fx.firmin_weights = fd;
    case {'vta', 'efield'}
        fmx = 50 * exp(1.2 * randn(rs, 10, 100)); fmx(:, 1:7) = 0;  % some fibres without in-window points
        amps = [1 2.5 4];
        fx.fiber_max_cstd = fmx; fx.amplitudes_mA = amps; fx.reference_mA = refmA; fx.threshold_Vm = thr;
        fx.expected_vta_cstd    = vta_segment_pct(fmx, amps, refmA, thr)';     % nAmp x 10
        fx.expected_efield_cstd = (mean(fmx, 2) * (amps / refmA))';           % nAmp x 10
    case 'distance'
        segs = cell(1, 10);
        for kk = 1:10, segs{kk} = [10*randn(rs, 30, 3) + kk*[1 0 0], (1:30)']; end
        c = [2.5 -1 4];
        fx.segs_cstd = segs; fx.centroid = c;
        fx.expected_dist_cstd = cellfun(@(f) min(vecnorm(f(:,1:3) - c, 2, 2)), segs);
end
end

function h = local_sha256(file)
% Hex SHA-256 of a file's bytes (Java, no toolbox).
md = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(file, 'r'); bytes = fread(fid, inf, '*uint8'); fclose(fid);
md.update(bytes);
h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end

function pm = local_paper_metrics(csvFile, label, cohort)
% Pull the Suppl. Table 2a numbers for this set from supptable2_ablation.csv
% (long format written by supptable2_ablation.m). Empty struct if absent.
pm = struct();
if ~isfile(csvFile), return; end
try
    T = readtable(csvFile, 'ReadVariableNames', false, 'TextType', 'string');
    sel = T.Var1 == cohort & T.Var2 == label;
    for r = find(sel)'
        pm.(char(T.Var3(r))) = struct('estimate', T.Var4(r), 'ci_low', T.Var5(r), 'ci_high', T.Var6(r));
    end
catch ME
    warning('paper metrics not read: %s', ME.message);
end
end
