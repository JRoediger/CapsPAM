% export_models_stimfit_postop.m
%
% StimFit-facing CapsulePredictor models: POSTOP-ONLY fits of the field feature sets on the
% FASTFIELD representation (per-fibre peak fields of the superposed StimFit E-field library:
% StimFit's per-contact templates on the warped StimFit grid, see route2_features.m /
% route2_postop_only_efield_vta.m).
% Same contract as scripts/main/export_models_for_capsulepredictor.m (compact GLME + PCA, golden
% rows, fixtures, SHA256SUMS), with the three differences a postop-only model needs:
%   * no cond term in the fixed effects (settings.train = 0 -> definemdlfm drops cond*),
%   * intercept-only random effect (1|hemID): re_cov is 1x1, re_cov_names {'(Intercept)'},
%   * PCA fitted on the postop rows only (applypcaonpam with trainind).
% Model names are <family>_<cohort>: vta_postop, efield_postop, logfield_postop; conductor and
% representation are registry and metadata fields (Jan, 2026-10-30).
% Decided 2026-10-29 (Jan): all StimFit-facing models postop-only; CapsulePredictor hosts every
% model option and StimFit selects one by name.
%
% Inputs : results/checkpoints/supp_vta_fibermax_sflib_spm_postop.mat (FEATURES = 'sflib_spm', default: features
%          read from each patient's StimFit library), or, FEATURES = 'sfgrid_spm_regen', the October features
%          results/checkpoints/supp_vta_fibermax_sfgrid_spm_postop_regen.mat (template features with
%          one patient's SPM fields regenerated on its current reconstruction, see
%          scripts/homogeneous/route2_postop_only_efield_vta.m; falls back to the paper-export
%          checkpoint with a warning), supp_vta_fibermax_spm_intraop.mat (row filler
%          only; intraop rows never enter the fit), route2_postop_only_efield_vta.mat (LOO metrics
%          copied into metadata when present).
% Output : models/stimfit_postop/<name>.mat + SHA256SUMS; optional copy to CP_MODELS_DIR (its
%          SHA256SUMS keeps the lines of the other models still present there).

% Feature source (FEATURES, kept by clearvars like CP_MODELS_DIR):
%   'sflib_spm' (default since 2026-12-15): supp_vta_fibermax_sflib_spm_postop.mat, per-fibre peaks read from
%       each patient's StimFit E-field library itself by CapsulePredictor's fastfield engine -- the features
%       CapsulePredictor and StimFit compute at run time (model_version 0.4-dev);
%   'sfgrid_spm_regen': the October 2026 features (paper SPM exports -> StimFit grid), model_version 0.3-dev.
%       The validation of 2026-12-15 found them up to |dp| 0.67 away from the libraries (two hemispheres
%       exported with the electrode 1.4-2.5 mm off), hence the retraining.
clearvars -except CP_MODELS_DIR FEATURES; close all; clc;
if ~exist('FEATURES', 'var') || isempty(FEATURES), FEATURES = 'sflib_spm'; end
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');
rng(42, 'twister');
DATA_ROOT = data_paths('DATA_ROOT');
REF_MA = 1.0; VTA_THRESH = 200; AMPS = 0.5:0.5:7; NGH = 40; ALPHA = 0.05; TOL_CI = 1e-6; TOL_BIT = 1e-12;
CONDUCTOR = 'spm'; REPRESENTATION = 'fastfield'; COHORT = 'postop';
outDir = fullfile(repoRoot, 'models', 'stimfit_postop'); if ~isfolder(outDir), mkdir(outDir); end

%% 1. Settings and scaffold (postop-only: train = 0, test = 0, (1|hemID))
settings = struct();
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10; settings.pamdata.Diam_run = 2:10;
settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true;
settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false; settings.useemg = false;
settings.randomEffects = '1|hemID'; settings.marginalizeRE = true;
settings.train = 0; settings.test = 0;
settings.n.intra = 5054; settings.n.post = 2576;
settings.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
s = definemdlfm(settings);
[d, ~, ov] = loadpamdata(s);                       % scaffold only (Code, hemID, cond, Amplitude, ClinAny)
nTraj = height(ov);
assert(height(d) == 14 * nTraj, 'flat table is not 14 rows per trajectory');
postRows = d.cond == 1; nI = sum(ov.cond == 0);
fprintf('Scaffold: %d rows, %d trajectories (%d postop trajectories, %d postop rows)\n', height(d), nTraj, sum(ov.cond == 1), nnz(postRows));

%% 2. Features in the fastfield representation
switch FEATURES
    case 'sflib_spm'
        ckT = fullfile(ckDir, 'supp_vta_fibermax_sflib_spm_postop.mat');
        assert(isfile(ckT), 'feature checkpoint missing: %s', ckT);
        modelVersion = '0.4-dev';
    case 'sfgrid_spm_regen'
        ckT = fullfile(ckDir, 'supp_vta_fibermax_sfgrid_spm_postop_regen.mat');
        if ~isfile(ckT)
            warning('regenerated checkpoint missing, using supp_vta_fibermax_sfgrid_spm_postop.mat');
            ckT = fullfile(ckDir, 'supp_vta_fibermax_sfgrid_spm_postop.mat');
        end
        modelVersion = '0.3-dev';
    otherwise
        error('FEATURES must be ''sflib_spm'' or ''sfgrid_spm_regen''');
end
fprintf('Features: %s (%s)\n', FEATURES, ckT);
Sp = load(ckT); Si = load(fullfile(ckDir, 'supp_vta_fibermax_spm_intraop.mat'));
kA = lower(string(ov.Code)) + "|" + lower(string(ov.Side)) + "|" + lower(string(ov.Contact));
kB = lower(string(Sp.ov_post.Code)) + "|" + lower(string(Sp.ov_post.Side)) + "|" + lower(string(Sp.ov_post.Contact));
assert(all(kA == kB), 'row order differs between loadpamdata and the template checkpoint');
fm = cell(nTraj, 1); fm(1:nI) = Si.fiberMaxAll(1:nI); fm(nI+1:nTraj) = Sp.fiberMaxAll(nI+1:nTraj);
assert(all(~cellfun(@isempty, fm)), 'fiber_max missing for %d trajectories', sum(cellfun(@isempty, fm)));
vtaF = nan(height(d), 10); fldF = nan(height(d), 10); logF = nan(height(d), 10);
for i = 1:nTraj
    v = fm{i}; rows = (i-1)*14 + (1:14);                       % [10 x 100] V/m at REF_MA, CSTd order
    for a = 1:14
        sc = AMPS(a) / REF_MA;
        vtaF(rows(a), :) = 100 * mean(v*sc >= VTA_THRESH, 2)';
        fldF(rows(a), :) = mean(v*sc, 2)';
        logF(rows(a), :) = mean(log1p(v*sc), 2)';
    end
end
assert(~any(isnan([vtaF(:); fldF(:); logF(:)])), 'NaN in feature matrices');

%% 3. Feature-set definitions
if strcmp(FEATURES, 'sflib_spm')
    repDesc = ['Fastfield representation (superposition of the patient''s StimFit E-field library), training ' ...
        'features read from the library itself: StimFit''s per-contact templates (OSS-DBS, SPM segmentation, ' ...
        'ColeCole4, electrode removed, encapsulation none, 5 mA monopolar, 0.33 mm lattice, scattered linear onto ' ...
        'the warped 0.4 mm StimFit grid), vector components interpolated at the PLIC fibre nodes on that grid ' ...
        '(CapsulePredictor fastfield_basis), magnitude, per-fibre peak, scaled to 1 mA: exactly the features ' ...
        'CapsulePredictor and StimFit compute at run time. Any contact configuration = weighted vector sum of the ' ...
        'per-contact templates before the peak (superposition validated 2026-10-29, |dp| <= 0.011).'];
else
    repDesc = ['Fastfield representation (superposition of the patient''s StimFit E-field library): the per-contact ' ...
        'OSS-DBS lattice (SPM segmentation, ColeCole4, electrode removed, encapsulation none, 5 mA monopolar, 0.33 mm) ' ...
        'interpolated onto the patient''s warped StimFit grid (scattered linear, as get_StimFit_native_fields builds ' ...
        'StimFit''s per-contact templates), vector components interpolated at the PLIC fibre nodes on that grid, ' ...
        'magnitude, per-fibre peak, scaled to 1 mA. Any contact configuration = weighted vector sum of the per-contact ' ...
        'templates before the peak (superposition validated 2026-10-29, |dp| <= 0.011).'];
end
sets = struct( ...
    'name',  {'vta', 'efield', 'logfield'}, ...
    'F',     {vtaF, fldF, logF}, ...
    'label', {'Ten-segment VTA', 'Ten-segment electric field', 'Ten-segment log electric field'}, ...
    'unit',  {'percent', 'V/m', 'log(1 + V/m)'}, ...
    'aggregation', { ...
        'Percent of the 100 fibres per segment whose per-fibre peak field magnitude at the row amplitude is >= 200 V/m: feat = 100*mean(fiber_max*A/1.0 >= 200, 2).', ...
        'Mean over the 100 fibres per segment of the per-fibre peak field magnitude at the row amplitude: feat = mean(fiber_max*A/1.0, 2) [V/m].', ...
        'Mean over the 100 fibres per segment of log1p of the per-fibre peak field magnitude at the row amplitude: feat = mean(log1p(fiber_max*A/1.0), 2).'});
looFile = fullfile(ckDir, 'route2_postop_only_efield_vta.mat'); LOO = struct();
if isfile(looFile), LOO = load(looFile).R; end
looKey = containers.Map({'vta', 'efield', 'logfield'}, {'VTA', 'FIELD', 'LOGFIELD'});

%% 4. Fit, build, verify, write
[gitStatus, gitHash] = system(['git -C "', repoRoot, '" rev-parse HEAD']);
gitHash = regexprep(strtrim(gitHash), '[^0-9a-f]', ''); if gitStatus ~= 0 || numel(gitHash) ~= 40, gitHash = 'unknown'; end
report = struct(); names = cell(1, numel(sets));
for k = 1:numel(sets)
    name = sprintf('%s_%s', sets(k).name, COHORT); names{k} = name; F = sets(k).F;
    fprintf('\n==== %s ====\n', name);
    sF = s; sF.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d', i), 1:10, 'UniformOutput', false)];
    sF = definemdlfm(sF);
    assert(~contains(sF.fm, 'cond') && contains(sF.fm, '(1|hemID)'), 'unexpected formula: %s', sF.fm);
    [scores, pcainfo] = applypcaonpam(F, sF, find(postRows));      % PCA on the postop rows only
    dF = d; for ni = 1:sF.ncomp, dF.(sprintf('PCAtract_%d', ni)) = scores(:, ni); end
    train = dF(postRows, :);
    warning('off', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
    glme = fitglme(train, sF.fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
    warning('on', 'stats:classreg:regr:lmeutils:StandardGeneralizedLinearMixedModel:BadFinalPLSolution');
    m = struct();
    m.feature_set     = sets(k).name;
    m.model_name      = name;
    m.glme_coef       = glme.Coefficients.Estimate(:);
    m.glme_coef_names = glme.CoefficientNames(:);
    m.glme_cov        = glme.CoefficientCovariance;
    [psi, ~, st]      = covarianceParameters(glme);
    assert(isscalar(psi) && isequal(size(psi{1}), [1 1]) && strcmp(st{1}.Name1{1}, '(Intercept)'), 'expected one 1x1 intercept random-effects block');
    m.re_cov          = psi{1};
    m.re_cov_names    = {'(Intercept)'};
    m.marginalizeRE   = true;
    m.marginalize_method = sprintf('gauss-hermite-%d', NGH);
    m.pca_coeff       = pcainfo.coeff;        % 10 x 4, CSTd order
    m.pca_mu          = pcainfo.mu;           % 1 x 10, CSTd order
    m.feature_recipe = struct( ...
        'n_features',     10, ...
        'segment_order',  'pca_coeff/pca_mu rows are CSTd_1..CSTd_10 (CapsPAM). CSTd_k == Seg_(11-k) of PLIC_Sahin2026. Engines return Seg_I..Seg_X; predict_capsule flips.', ...
        'aggregation',    sets(k).aggregation, ...
        'units',          sets(k).unit, ...
        'threshold_Vm',   VTA_THRESH * strcmp(sets(k).name, 'vta'), ...
        'reference_mA',   REF_MA, ...
        'cond_pinned',    1, ...
        'amplitude_unit', 'mA', ...
        'pca_components', sF.ncomp, ...
        'pca_note',       'MATLAB pca() on raw unscaled features of the postop rows, centred by pca_mu; scores = (feat - pca_mu) * pca_coeff', ...
        'conductor',      CONDUCTOR, ...
        'representation', REPRESENTATION, ...
        'representation_note', repDesc, ...
        'tissue_model',   'SPM unified segmentation, Cole-Cole 4, electrode removed, encapsulation none', ...
        'connectome',     'PLIC_Sahin2026 (10 segments x 100 fibres per side)');
    m.metadata = struct( ...
        'model_version',     modelVersion, ...
        'model_name',        name, ...
        'conductor',         CONDUCTOR, 'representation', REPRESENTATION, 'cohort', COHORT, ...
        'capspam_commit',    gitHash, ...
        'export_script',     'scripts/main/export_models_stimfit_postop.m', ...
        'export_date',       char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), ...
        'matlab_version',    version, ...
        'formula',           sF.fm, ...
        'fit_method',        'Laplace', ...
        'n_obs',             glme.NumObservations, ...
        'residual_df',       glme.DFE, ...
        'n_fixed_effects',   numel(m.glme_coef), ...
        'training_n_intraop', 0, ...
        'training_n_postop', sum(ov.cond == 1), ...
        'training_patients', numel(unique(ov.Code(ov.cond == 1))), ...
        'feature_checkpoint', ['results/checkpoints/', char(regexprep(ckT, '^.*[\\/]', ''))], ...
        'cohort_site',       'Charite Berlin', ...
        'license',           'PolyForm-Noncommercial-1.0.0', ...
        'ci_alpha',          ALPHA, 'ci_quantile', '', ...
        'note',              'Postop-only StimFit-facing model on the fastfield representation (superposed StimFit E-field library). Compact form, no embedded training data.');
    lk = matlab.lang.makeValidName(sprintf('%s_%s_1|hemID', FEATURES, looKey(sets(k).name)));
    assert(isfield(LOO, lk), 'LOO metrics %s missing in route2_postop_only_efield_vta.mat', lk);
    if isfield(LOO, lk), r = LOO.(lk); m.metadata.loo_metrics_postop = struct('COD', r.stats.R2, 'AUC', r.stats.AUC, 'MAE', r.stats.MAE, 'Brier', r.brier, 'BSS', r.bss, 'source', 'scripts/homogeneous/route2_postop_only_efield_vta.m'); end
    % 4c. Golden rows: feature percentiles of the postop training rows
    Fpost = F(postRows, :); pct = [5 20 35 50 65 80 95];
    featC = [prctile(Fpost, pct, 1); mean(Fpost, 1)]; ampG = [1 2 3 4 5 6 7 2.5]';
    tbl = table(ampG, 'VariableNames', {'Amplitude'}); tbl.hemID = categorical(repmat({'golden'}, 8, 1));
    pcG = bsxfun(@minus, featC, m.pca_mu) * m.pca_coeff;
    for ni = 1:sF.ncomp, tbl.(sprintf('PCAtract_%d', ni)) = pcG(:, ni); end
    [p0, ci0] = predict(glme, tbl, 'Conditional', false);
    X = local_design(m.glme_coef_names, 1, ampG, pcG); eta = X * m.glme_coef; se = sqrt(sum((X * m.glme_cov) .* X, 2));
    assert(max(abs(1 ./ (1 + exp(-eta)) - p0)) < 1e-12, 'design matrix does not reproduce predict()');
    sat = 1e-6; ok = p0 > sat & p0 < 1 - sat & ci0(:, 1) > sat & ci0(:, 2) < 1 - sat;
    fprintf('golden rows: %d/%d non-saturated\n', sum(ok), numel(ok)); assert(sum(ok) >= 3, 'too few non-saturated golden rows');
    qt = tinv(1 - ALPHA/2, glme.DFE); qz = norminv(1 - ALPHA/2);
    devT = max(abs(local_logit(ci0(ok, 2)) - (eta(ok) + qt*se(ok)))); devZ = max(abs(local_logit(ci0(ok, 2)) - (eta(ok) + qz*se(ok))));
    if devT <= devZ, m.metadata.ci_quantile = 't'; q = qt; else, m.metadata.ci_quantile = 'z'; q = qz; end
    fprintf('[V4] CI quantile: t-dev %.2e, z-dev %.2e -> ''%s''\n', devT, devZ, m.metadata.ci_quantile);
    assert(min(devT, devZ) < TOL_CI, 'neither t nor z reproduces predict()''s CI');
    v = m.re_cov(1, 1);                                              % intercept-only random effect
    featN = fliplr(featC);
    probG = local_gh(eta, v, NGH); cloG = local_gh(eta - q*se, v, NGH); cupG = local_gh(eta + q*se, v, NGH);
    g = repmat(struct('feat', [], 'amplitude', [], 'prob', [], 'ci_low', [], 'ci_up', [], 'eta', [], 'se', [], 'cond', 1), 1, 8);
    for r = 1:8, g(r).feat = featN(r, :); g(r).amplitude = ampG(r); g(r).prob = probG(r); g(r).ci_low = cloG(r); g(r).ci_up = cupG(r); g(r).eta = eta(r); g(r).se = se(r); end
    m.golden = g;
    fx = struct('segment_order', 'golden(r).feat is natural order: feat(1) = Seg_I ... feat(10) = Seg_X (feature-engine output)');
    fx.prob_re0 = p0; fx.ci_predict_marginalised = [local_gh(local_logit(ci0(:, 1)), v, NGH), local_gh(local_logit(ci0(:, 2)), v, NGH)];
    fx.feature_fixture = local_feature_fixture(sets(k).name, REF_MA, VTA_THRESH);
    m.fixtures = fx;
    % [V2] every postop training row: compact model + GH vs predict() + GH
    pAll = predict(glme, train, 'Conditional', false); pRef = local_gh(local_logit(pAll), v, NGH);
    Xall = local_design(m.glme_coef_names, 1, train.Amplitude, table2array(train(:, arrayfun(@(i) sprintf('PCAtract_%d', i), 1:sF.ncomp, 'UniformOutput', false))));
    pCmp = local_gh(Xall * m.glme_coef, v, NGH); dev2 = max(abs(pCmp - pRef));
    fprintf('[V2] compact model vs predict()+GH on %d postop rows: max |d| = %.2e\n', height(train), dev2); assert(dev2 < 1e-9, 'in-sample reproduction failed');
    outFile = fullfile(outDir, [name '.mat']); save(outFile, '-struct', 'm'); info = dir(outFile);
    fprintf('wrote %s (%d bytes) | formula %s | n_obs %d | RE var %.3f\n', outFile, info.bytes, sF.fm, glme.NumObservations, v);
    report.(sets(k).name) = struct('ci', m.metadata.ci_quantile, 'dev_insample', dev2, 'n_obs', glme.NumObservations, 'df', glme.DFE, 're_var', v);
end

%% 5. Summary, SHA256SUMS, optional copy
fprintf('\n==== export summary (postop-only, %s, %s) ====\n', CONDUCTOR, REPRESENTATION);
for k = 1:numel(sets), r = report.(sets(k).name); fprintf('%-28s ci=%s dev_insample=%.2e n_obs=%d df=%d re_var=%.3f\n', names{k}, r.ci, r.dev_insample, r.n_obs, r.df, r.re_var); end
fid = fopen(fullfile(outDir, 'SHA256SUMS'), 'w');
for k = 1:numel(sets), h = local_sha256(fullfile(outDir, [names{k} '.mat'])); fprintf(fid, '%s  %s\n', h, [names{k} '.mat']); fprintf('sha256 %s  %s\n', h, [names{k} '.mat']); end
fclose(fid);
if exist('CP_MODELS_DIR', 'var') && ~isempty(CP_MODELS_DIR)
    if ~isfolder(CP_MODELS_DIR), mkdir(CP_MODELS_DIR); end
    for k = 1:numel(sets), copyfile(fullfile(outDir, [names{k} '.mat']), fullfile(CP_MODELS_DIR, [names{k} '.mat'])); end
    local_merge_sums(fullfile(outDir, 'SHA256SUMS'), fullfile(CP_MODELS_DIR, 'SHA256SUMS'));
    fprintf('copied %d model files + SHA256SUMS to %s\n', numel(sets), CP_MODELS_DIR);
end
fprintf('\n==== export complete ====\n');

%% ── Local helpers (verbatim from export_models_for_capsulepredictor.m where applicable) ──
function X = local_design(coef_names, cond, amplitude, pcs)
n = numel(amplitude); p = numel(coef_names); X = ones(n, p);
for j = 1:p
    if strcmp(coef_names{j}, '(Intercept)'), continue; end
    parts = strsplit(coef_names{j}, ':'); v = ones(n, 1);
    for t = 1:numel(parts)
        if strcmp(parts{t}, 'cond'), v = v .* (double(cond) * ones(n, 1));
        elseif strcmp(parts{t}, 'Amplitude'), v = v .* amplitude(:);
        elseif startsWith(parts{t}, 'PCAtract_'), v = v .* pcs(:, str2double(parts{t}(10:end)));
        else, error('unknown term %s', parts{t});
        end
    end
    X(:, j) = v;
end
end
function e = local_logit(p)
p = min(max(p, realmin), 1 - eps/2); e = log(p ./ (1 - p)); e = max(min(e, 600), -600);
end
function p = local_gh(eta, v, n)
i = 1:n-1; a = sqrt(i / 2); J = diag(a, 1) + diag(a, -1);
[V, D] = eig(J); [x, sidx] = sort(diag(D)); w = (V(1, sidx) .^ 2)' * sqrt(pi);
sd = sqrt(max(v, 0)); p = zeros(size(eta));
for k = 1:n, p = p + (w(k) / sqrt(pi)) * (1 ./ (1 + exp(-(eta + sqrt(2) * sd .* x(k))))); end
p = min(max(p, 0), 1);
end
function fx = local_feature_fixture(name, refmA, thr)
rs = RandStream('twister', 'Seed', 7);
fmx = 50 * exp(1.2 * randn(rs, 10, 100)); fmx(:, 1:7) = 0; amps = [1 2.5 4];
fx = struct('name', name, 'fiber_max_cstd', fmx, 'amplitudes_mA', amps, 'reference_mA', refmA, 'threshold_Vm', thr);
fx.expected_vta_cstd      = vta_segment_pct(fmx, amps, refmA, thr)';
fx.expected_efield_cstd   = (mean(fmx, 2) * (amps / refmA))';
fx.expected_logfield_cstd = cell2mat(arrayfun(@(a) mean(log1p(fmx * a / refmA), 2)', amps', 'UniformOutput', false));
end
function local_merge_sums(src, dst)
% The target SHA256SUMS lists other models too: keep its lines for files still present there,
% replace the lines of the exported models.
new = local_lines(src); old = {}; if isfile(dst), old = local_lines(dst); end
fileOf = @(L) regexprep(L, '^\S+\s+', '');
keep = old(~ismember(fileOf(old), fileOf(new)));
keep = keep(cellfun(@(f) isfile(fullfile(fileparts(dst), f)), fileOf(keep)));
fid = fopen(dst, 'w'); fprintf(fid, '%s\n', keep{:}, new{:}); fclose(fid);
end
function L = local_lines(file)
L = splitlines(strtrim(fileread(file))); L = L(~cellfun(@isempty, L))';
end
function h = local_sha256(file)
md = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(file, 'r'); bytes = fread(fid, inf, '*uint8'); fclose(fid); md.update(bytes);
h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
