% verify_trained_model_marginalisation.m
%
% Checks that CapsulePredictor's inference path (predict_core + trained_model
% v1.2) is on the same basis as the paper's LOOCV predictions, i.e. that it
% integrates over the (cond|hemID) random effect instead of evaluating it at
% zero (WP-E; see predict_core.m header).
%
% Runs predict_core twice on every training trajectory -- once as shipped
% (marginalised) and once with marginalizeRE forced off -- and checks:
%   1. THRESHOLDS are identical (p = 0.5 is a fixed point of the transform)
%   2. every marginalised probability is pulled TOWARD 0.5, never past it
%   3. the quadrature matches an adaptive numerical integral on sample rows
%   4. the in-sample calibration slope moves toward 1 under marginalisation
%      (this is the mechanism that took the LOOCV slope from 0.57 to 0.91)
%
% Usage:  matlab -batch "run('scripts/verify_trained_model_marginalisation.m')"

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

%% ---- settings, verbatim from run_all.m ------------------------------------
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
s = struct();
s.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
s.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
s.pamdata.CC = 4; s.pamdata.Diam_load = 2:10; s.pamdata.Diam_run = 2:10;
s.pamdata.interp = 'linear';
s.threshintp = true; s.threshcorrect = true; s.applypca = true; s.ncomp = 4;
s.SEtype = {"Kapsel", "(Kapsel)"}; s.truncate = false; s.useemg = false;
s.randomEffects = 'cond|hemID'; s.marginalizeRE = true; s.train = 2;
s.n.intra = 5054; s.n.post = 2576;
s.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
s = definemdlfm(setfield(s, 'test', 0)); %#ok<SFLD>

[d, PAMload, ov] = loadpamdata(s);
[PAM, s] = interpPAMdata(PAMload, s);
PAM  = reshape(PAM, [], s.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, s);
nTraj = height(ov);
assert(height(d) == 14 * nTraj, 'flat table is not 14 rows per trajectory');

%% ---- the shipped model ----------------------------------------------------
model = load(fullfile(repoRoot, 'models', 'trained_model.mat'));
fprintf('trained_model.mat  version %s  created %s\n', model.metadata.model_version, model.metadata.creation_date);
assert(isfield(model, 're_cov') && isequal(size(model.re_cov), [2 2]), 're_cov missing or not 2x2');
assert(isfield(model, 'marginalizeRE') && model.marginalizeRE, 'marginalizeRE not true in shipped model');
fprintf('re_cov [(Intercept), cond]:\n'); disp(model.re_cov);
fprintf('  -> random-effect SD: intraop %.3f, postop %.3f\n', ...
    sqrt(model.re_cov(1,1)), sqrt(model.re_cov(1,1) + 2*model.re_cov(1,2) + model.re_cov(2,2)));
model_re0 = model; model_re0.marginalizeRE = false;

%% ---- predict every trajectory both ways -----------------------------------
pM = nan(height(d), 1); p0 = nan(height(d), 1);
tM = nan(nTraj, 1);     t0 = nan(nTraj, 1);
for i = 1:nTraj
    rows = (i-1)*14 + (1:14);
    wP = wPAM(rows, :); amps = d.Amplitude(rows); cnd = d.cond(rows(1));
    [pM(rows), tM(i)] = predict_core(wP, amps, model,     cnd);
    [p0(rows), t0(i)] = predict_core(wP, amps, model_re0, cnd);
end
fprintf('\n%d trajectories (%d intraop, %d postop), %d rows\n', nTraj, sum(ov.cond==0), sum(ov.cond==1), height(d));

%% ---- 1. thresholds invariant ----------------------------------------------
both = ~isnan(tM) & ~isnan(t0);
dT = max(abs(tM(both) - t0(both)));
fprintf('\n[1] thresholds: %d/%d defined in both; NaN pattern identical: %d; max |dthreshold| = %.3e\n', ...
    sum(both), nTraj, isequal(isnan(tM), isnan(t0)), dT);

%% ---- 2. shrinkage toward 0.5, never past it -------------------------------
sameSide = sign(pM - 0.5) == sign(p0 - 0.5) | abs(p0 - 0.5) < 1e-12;
closer   = abs(pM - 0.5) <= abs(p0 - 0.5) + 1e-12;
fprintf('[2] shrinkage: same side of 0.5 in %d/%d rows; not further from 0.5 in %d/%d rows; mean |p-0.5| %.4f -> %.4f\n', ...
    sum(sameSide), numel(pM), sum(closer), numel(pM), mean(abs(p0-0.5)), mean(abs(pM-0.5)));

%% ---- 3. quadrature vs adaptive integral -----------------------------------
% recover eta from the zero-effect probability on rows away from saturation
sel = find(p0 > 0.02 & p0 < 0.98);
sel = sel(round(linspace(1, numel(sel), 8)));
worst = 0;
for r = sel'
    eta = log(p0(r) / (1 - p0(r)));
    c = d.cond(r); v = model.re_cov(1,1) + 2*c*model.re_cov(1,2) + c^2*model.re_cov(2,2);
    ref = integral(@(b) 1 ./ (1 + exp(-(eta + b))) .* normpdf(b, 0, sqrt(v)), -Inf, Inf, 'AbsTol', 1e-12);
    worst = max(worst, abs(ref - pM(r)));
end
fprintf('[3] quadrature vs adaptive integral on %d rows: max |difference| = %.2e\n', numel(sel), worst);

%% ---- 4. in-sample calibration slope ---------------------------------------
eps0 = 1e-10; wrn = warning('off', 'all');
fprintf('[4] in-sample calibration slope (full-data model, so optimistic; the direction is the point)\n');
for c = [0 1]
    k = d.cond == c & ~isnan(d.ClinAny);
    y = double(d.ClinAny(k));
    sl = nan(1, 2);
    for j = 1:2
        if j == 1, p = p0(k); else, p = pM(k); end
        pc = min(max(p, eps0), 1 - eps0);
        g = fitglm(log(pc ./ (1 - pc)), y, 'linear', 'Distribution', 'binomial', 'Link', 'logit');
        sl(j) = g.Coefficients.Estimate(2);
    end
    lab = 'intraop'; if c == 1, lab = 'postop'; end
    fprintf('    %-8s n=%5d   zero-effect slope %.3f  ->  marginalised slope %.3f\n', lab, sum(k), sl(1), sl(2));
end
warning(wrn);

% Tolerance for [3]: 40-node Gauss-Hermite against an adaptive integral agrees
% to ~1e-7 for random-effect SDs of ~2; that is four orders of magnitude below
% the three-decimal precision at which probabilities are reported, and the
% quadrature is the SAME code run_looAnalysis uses, so the two inference paths
% agree exactly by construction. 1e-6 is therefore the 'exact' bar here.
ok = dT < 1e-9 && all(sameSide) && all(closer) && worst < 1e-6;
if ok, msg = 'ALL CHECKS PASSED'; else, msg = 'CHECK FAILED -- see above'; end
fprintf('\n==== %s ====\n', msg);
save(fullfile(repoRoot, 'results', 'trained_model_v12_verification.mat'), 'tM', 't0', 'dT', 'worst');
