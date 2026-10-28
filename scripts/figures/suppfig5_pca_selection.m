% suppfig5_pca_selection.m  —  Supplementary Figure 5 (NPJ Digital Medicine 2026)
%
% Justification for retaining ncomp = 4 principal components in the GLME.
%
%   Panel a  Pooled out-of-fold LOOCV R² (COD) on trajectory-level threshold
%            predictions, as a function of the number of retained PCs
%            (k = 1 ... 10).  Predictions are pooled across both cohorts
%            (intraop + postop) and a single R² = 1 − SS_res/SS_tot is
%            computed over the combined vector of held-out predictions.
%   Panel b  Per-component and cumulative variance explained by the PCA of
%            the diameter-weighted PAM matrix (all rows of both cohorts).
%
% The sweep calls run_looAnalysis once per k per cohort — ~280 GLME fits
% total, typically 5–10 min.  Intermediate results are cached in
% results/suppfig5_pca_selection/r2_sweep.mat so the figure can be re-rendered without
% re-running the LOOCV.  Delete that file to force recomputation.

clearvars; close all; clc;

%% 0. Paths + seed
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir = fullfile(repoRoot, 'results', 'suppfig5_pca_selection');
if ~exist(outDir, 'dir'), mkdir(outDir); end
cacheFile = fullfile(outDir, 'r2_sweep.mat');

% Neutral accent colour (not cohort-specific)
accent = [0.08 0.55 0.55];

%% 1. Shared settings (mirror scripts/run_all.m)
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca      = true;
settings.ncomp         = 4;   % placeholder; overwritten per iteration below
settings.SEtype        = {"Kapsel", "(Kapsel)"};
settings.useemg        = false;
settings.train         = 2;
settings.n.intra       = 5054;
settings.n.post        = 2576;
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

k_vals = 1:10;

%% 2. Sweep pooled R² across k (cached)
if exist(cacheFile, 'file')
    fprintf('Loading cached R² sweep from %s\n', cacheFile);
    load(cacheFile, 'k_vals', 'R2', 'R2_intra', 'R2_post', 'wPAM_all');
else
    fprintf('\nRunning LOOCV sweep — k = 1 … %d  (this takes a few minutes)\n', max(k_vals));
    [R2, R2_intra, R2_post, wPAM_all] = sweep_R2(settings, k_vals);
    save(cacheFile, 'k_vals', 'R2', 'R2_intra', 'R2_post', 'wPAM_all', '-v7.3');
    fprintf('Cache written: %s\n', cacheFile);
end

%% 3. PCA variance on the full diameter-weighted PAM matrix
[~, ~, ~, ~, explained] = pca(wPAM_all);
explained = explained(:)';   % row
while numel(explained) < numel(k_vals)
    explained(end+1) = 0; %#ok<SAGROW>
end
explained = explained(1:numel(k_vals));
cumvar    = cumsum(explained);

%% 4. Summary table (R² reported as percent to match paper / manuscript)
stats = table(k_vals', 100*R2', 100*R2_intra', 100*R2_post', explained', cumvar', ...
    'VariableNames', {'k','pooled_R2_pct','R2_intraop_pct','R2_postop_pct', ...
                      'per_PC_variance','cumulative_variance'});
disp(stats);
writetable(stats, fullfile(outDir, 'suppfig5_statistics.csv'));

%% 5. Sanity checks
i4 = find(k_vals == 4, 1);
fprintf('\n--- Sanity at k = 4 ---\n');
% Reference values are the REVISED primary model (train=2, (cond|hemID),
% marginalizeRE): the originally published fixed-effects figures were
% 30.9% / 35.3%. COD is read at p=0.5, a fixed point of the marginalisation,
% so these do not depend on settings.marginalizeRE.
fprintf('  Intraop R²   = %5.1f%% (primary model: 31.6%%)\n', R2_intra(i4)*100);
fprintf('  Postop R²    = %5.1f%% (primary model: 38.3%%)\n', R2_post(i4)*100);
fprintf('  Pooled R²    = %5.1f%%\n',                 R2(i4)*100);
fprintf('  Cum. variance = %.1f%% (paper: ~98%%)\n',  cumvar(i4));

if cumvar(i4) < 90 || cumvar(i4) > 100
    warning('supp_fig4: cumulative variance at k=4 is %.1f%% — expected ~98%%.', cumvar(i4));
end
if any(diff(R2(1:i4)) < -0.02)
    warning('supp_fig4: R² drops by >2 pp somewhere in k=1..4 — inspect stability.');
end

%% 6. Figure (plot R² as percent for consistency with CSV and paper)
fig = plot_suppfig5_pca(k_vals, 100*R2, explained, cumvar, 4, accent);
exportgraphics(fig, fullfile(outDir, 'suppfig5_pca_selection.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'suppfig5_pca_selection.png'), 'Resolution', 300);

fprintf('\nOutputs written to: %s\n', outDir);


%% ── Local helper: sweep R² (trajectory-level COD) over k ─────────────────

function [R2_pooled, R2_intra, R2_post, wPAM_post] = sweep_R2(settings, k_vals)
% For each k, run the LOOCV pipeline once per cohort and compute the pooled
% coefficient of determination on trajectory-level threshold predictions
% (overview.yhat vs. overview.ClinAny where ClinAny here = continuous
% threshold in mA).  wPAM_post (all rows, both cohorts) is returned for the
% PCA-variance panel.

% -- Load both cohorts once ------------------------------------------------
s_post  = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d_post_orig, PAMload_post, ov_post_orig] = loadpamdata(s_post);
[PAM_post, s_post] = interpPAMdata(PAMload_post, s_post);
PAM_post = reshape(PAM_post, [], s_post.pamdata.nrun)';
wPAM_post = ApplyDiamWeightPAM(PAM_post, s_post);

s_intra = definemdlfm(setfield(settings, 'test', 1)); %#ok<SFLD>
[d_intra_orig, PAMload_intra, ov_intra_orig] = loadpamdata(s_intra);
[PAM_intra, s_intra] = interpPAMdata(PAMload_intra, s_intra);
PAM_intra = reshape(PAM_intra, [], s_intra.pamdata.nrun)';
wPAM_intra = ApplyDiamWeightPAM(PAM_intra, s_intra);

K = numel(k_vals);
R2_pooled = nan(1, K);
R2_intra  = nan(1, K);
R2_post   = nan(1, K);

for i = 1:K
    k = k_vals(i);
    t0 = tic;
    fprintf('  k = %2d/%d ... ', k, max(k_vals));

    % --- postop cohort (test=0): held-out rows = postop (cond==1) ---
    s_post.ncomp = k;
    s_post       = definemdlfm(s_post);
    d_p  = d_post_orig;   ov_p = ov_post_orig;
    rng(42, 'twister');
    [~, ov_p, ~, ~] = run_looAnalysis(d_p, ov_p, s_post, wPAM_post);

    % --- intraop cohort (test=1): held-out rows = intraop (cond==0) ---
    s_intra.ncomp = k;
    s_intra       = definemdlfm(s_intra);
    d_i  = d_intra_orig;  ov_i = ov_intra_orig;
    rng(42, 'twister');
    [~, ov_i, ~, ~] = run_looAnalysis(d_i, ov_i, s_intra, wPAM_intra);

    % Pool held-out trajectory-level predictions.  overview.yhat is NaN for
    % rows not in the held-out fold; overview.ClinAny is NaN where no
    % threshold was reached — both are excluded.
    yhat_pooled = [ov_p.yhat;    ov_i.yhat];
    y_pooled    = [ov_p.ClinAny; ov_i.ClinAny];
    mask = ~isnan(yhat_pooled) & ~isnan(y_pooled);

    R2_pooled(i) = getCoD(yhat_pooled(mask), y_pooled(mask));
    R2_post(i)   = getCoD(ov_p.yhat,  ov_p.ClinAny);
    R2_intra(i)  = getCoD(ov_i.yhat,  ov_i.ClinAny);

    fprintf('R² = %5.1f%% (intra %5.1f%% / post %5.1f%%)  [%.1fs]\n', ...
            R2_pooled(i)*100, R2_intra(i)*100, R2_post(i)*100, toc(t0));
end
end
