% supp_table2_sensitivity.m  —  Supplementary Table 2 (NPJ Digital Medicine 2026)
%
% Five sensitivity-analysis variants of the primary joint GLM pipeline
% (plus one INTERNAL mixed-effects robustness check, not written to the
%  supplementary table).  Each variant is run through the full LOOCV
% pipeline (scripts/run_all.m style) and the per-cohort AUC / COD / MAE
% are collected via mdl_stats.
%
% Variants written to supp_table2_sensitivity.xlsx (one row each):
%   1. Primary                — joint GLM, clinical SEtype = {Kapsel, (Kapsel)}
%   2. EMG-derived threshold  — joint GLM, EMG-HFS thresholds (SEtype bypassed)
%   3. Intraop-only           — fit only on cond = 0, clinical
%   4. Postop-only            — fit only on cond = 1, clinical
%   5. Dysarthria-extended    — joint GLM, SEtype += "Dysarthrie"
%
% INTERNAL check (separate CSV):
%   6. Mixed effects — primary formula + (1|Code) random intercept per patient
%      HALTS if |Δ| exceeds:  ΔAUC > 0.02, ΔCOD > 5 pp, ΔMAE > 0.2 mA.
%
% Expected runtime: ≈ 10–15 min (≈ 10 LOOCV arms × ~15 folds).  Intermediate
% stats are cached in results/supp_table2/stats_cache.mat so re-runs only
% re-render the table.  Delete the cache to force full recomputation.

clearvars; close all; clc;

%% 0. Paths + seed
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir = fullfile(repoRoot, 'results', 'supp_table2');
if ~exist(outDir, 'dir'), mkdir(outDir); end
cacheFile = fullfile(outDir, 'stats_cache.mat');

%% 1. Shared settings (mirrors scripts/run_all.m)
DATA_ROOT              = 'F:\IC-PAM\OGER_Analyse\Data';
base.pth_clindata      = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata       = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC        = 4;
base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run  = 2:10;
base.pamdata.interp    = 'linear';
base.threshintp        = true;
base.threshcorrect     = true;
base.applypca          = true;
base.ncomp             = 4;
base.n.intra           = 5054;
base.n.post            = 2576;
base.mdl.predictor     = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 2. Run all variants (cached)
if exist(cacheFile, 'file')
    fprintf('Loading cached sensitivity stats from %s\n', cacheFile);
    load(cacheFile, 'results');
else
    fprintf('\nRunning six sensitivity variants (takes ~10–15 min)\n');
    results = run_all_variants(base);
    save(cacheFile, 'results', '-v7.3');
    fprintf('Cache written: %s\n', cacheFile);
end

%% 3. Primary-model sanity check vs. manuscript
% Revised primary model (train=2, (cond|hemID), marginalizeRE=true; run_all.m
% header). The originally published fixed-effects values were 0.95 / 0.97,
% 30.9 / 35.3, 0.84 / 0.59.
paper = struct('AUC_intraop', 0.946, 'AUC_postop', 0.973, ...
               'COD_intraop', 31.6, 'COD_postop', 38.3, ...
               'MAE_intraop', 0.83, 'MAE_postop', 0.59);
fprintf('\n--- Primary-model sanity check (|Δ| > 0.01 halts) ---\n');
check_pair('AUC_intraop',  results.primary.AUC_intraop, paper.AUC_intraop,  0.01);
check_pair('AUC_postop',   results.primary.AUC_postop,  paper.AUC_postop,   0.01);
check_pair('COD_intraop',  results.primary.COD_intraop, paper.COD_intraop,  0.1);  % percentage points rounded to 0.1
check_pair('COD_postop',   results.primary.COD_postop,  paper.COD_postop,   0.1);
check_pair('MAE_intraop',  results.primary.MAE_intraop, paper.MAE_intraop,  0.01);
check_pair('MAE_postop',   results.primary.MAE_postop,  paper.MAE_postop,   0.01);

%% 4. EMG-variant sanity check
emg_paper = struct('AUC_intraop', 0.93, 'AUC_postop', 0.96, ...
                   'COD_intraop', 24.6, 'COD_postop', 32.8);
fprintf('\n--- EMG-variant sanity check ---\n');
fprintf('  AUC intraop = %.3f (paper: %.2f)\n', results.emg.AUC_intraop, emg_paper.AUC_intraop);
fprintf('  AUC postop  = %.3f (paper: %.2f)\n', results.emg.AUC_postop,  emg_paper.AUC_postop);
fprintf('  COD intraop = %.1f%% (paper: %.1f%%)\n', results.emg.COD_intraop, emg_paper.COD_intraop);
fprintf('  COD postop  = %.1f%% (paper: %.1f%%)\n', results.emg.COD_postop,  emg_paper.COD_postop);

%% 5. Mixed-effects robustness check (INTERNAL)
fprintf('\n--- Mixed-effects robustness (primary + (1|Code)) ---\n');
me    = results.mixed;
pri   = results.primary;
dAUCi = abs(me.AUC_intraop - pri.AUC_intraop);
dAUCp = abs(me.AUC_postop  - pri.AUC_postop);
dCODi = abs(me.COD_intraop - pri.COD_intraop);
dCODp = abs(me.COD_postop  - pri.COD_postop);
dMAEi = abs(me.MAE_intraop - pri.MAE_intraop);
dMAEp = abs(me.MAE_postop  - pri.MAE_postop);
fprintf('  ΔAUC intraop = %.3f  postop = %.3f  (limit 0.02)\n', dAUCi, dAUCp);
fprintf('  ΔCOD intraop = %.2f  postop = %.2f  pp  (limit 5)\n', dCODi, dCODp);
fprintf('  ΔMAE intraop = %.3f  postop = %.3f  mA  (limit 0.20)\n', dMAEi, dMAEp);
me_tbl = table("mixed_effects", me.n_intraop, me.n_postop, ...
               round(me.AUC_intraop,3), round(me.AUC_postop,3), ...
               round(me.COD_intraop,3), round(me.COD_postop,3), ...
               round(me.MAE_intraop,3), round(me.MAE_postop,3), ...
    'VariableNames', {'variant','n_sites_intraop','n_contacts_postop', ...
                      'AUC_intraop','AUC_postop','COD_intraop','COD_postop', ...
                      'MAE_intraop','MAE_postop'});
me_xlsx = fullfile(outDir, 'supp_internal_mixed_effects_check.xlsx');
if exist(me_xlsx, 'file'), delete(me_xlsx); end
writetable(me_tbl, me_xlsx);
fprintf('Wrote internal xlsx: supp_internal_mixed_effects_check.xlsx\n');
if dAUCi > 0.02 || dAUCp > 0.02 || dCODi > 5 || dCODp > 5 || dMAEi > 0.2 || dMAEp > 0.2
    error(['supp_table2: mixed-effects variant deviates from primary beyond ', ...
           'tolerance.  Review before proceeding.']);
end

%% 6. Build Supplementary Table 2
variants = {'primary','emg','intraop_only','postop_only','dysarthria'};
labels   = {'Primary model (clinical thresholds)', ...
            'EMG-derived thresholds', ...
            'Intraop-only model', ...
            'Postop-only model', ...
            'Dysarthria-extended endpoint'};

rows = cell(numel(variants), 1);
for i = 1:numel(variants)
    r = results.(variants{i});
    rows{i} = {labels{i}, ...
               nanOrInt(r.n_intraop),  nanOrInt(r.n_postop), ...
               nanOrFmt(r.AUC_intraop), nanOrFmt(r.AUC_postop), ...
               nanOrFmt(r.COD_intraop), nanOrFmt(r.COD_postop), ...
               nanOrFmt(r.MAE_intraop), nanOrFmt(r.MAE_postop)};
end
T = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'Model_variant','n_sites_intraop','n_contacts_postop', ...
     'AUC_intraop','AUC_postop','COD_intraop','COD_postop', ...
     'MAE_intraop','MAE_postop'});
% Round all numeric columns to 3 decimals
T.AUC_intraop = round(T.AUC_intraop, 3);
T.AUC_postop  = round(T.AUC_postop,  3);
T.COD_intraop = round(T.COD_intraop, 3);
T.COD_postop  = round(T.COD_postop,  3);
T.MAE_intraop = round(T.MAE_intraop, 3);
T.MAE_postop  = round(T.MAE_postop,  3);

fprintf('\n=== Supplementary Table 2: Sensitivity analyses ===\n');
disp(T);

xlsxPath = fullfile(outDir, 'supp_table2_sensitivity.xlsx');
if exist(xlsxPath, 'file'), delete(xlsxPath); end
writetable(T, xlsxPath);
fprintf('Wrote %s\n', xlsxPath);
% Clean up any previously-generated .csv so the output folder has only xlsx.
for leg = {'supp_table2_sensitivity.csv', 'supp_internal_mixed_effects_check.csv'}
    legacy = fullfile(outDir, leg{1});
    if exist(legacy, 'file'), delete(legacy); end
end
fprintf('Outputs written to: %s\n', outDir);


%% ── Helpers ───────────────────────────────────────────────────────────────

function results = run_all_variants(base)
% Run LOOCV for each variant, collect {AUC, COD, MAE, n} per cohort.

% Three underlying data loads (keyed by the tuple that drives data selection)
fprintf('\nLoading data (3 passes for different SEtype / useemg settings)\n');
data_primary = load_pam_data(base, false, {"Kapsel","(Kapsel)"});
data_emg     = load_pam_data(base, true,  {"Kapsel","(Kapsel)"});
% "Dysarthrie_any" sentinel: treat ANY dysarthria observation (dose-limiting
% OR non-limiting) as a SE event, and use min(limiting, non-limiting) when
% the non-limiting SE was dysarthria.  Corrects the earlier formulation
% which only counted dose-limiting dysarthria.  See addclindata_post.m.
data_dysarth = load_pam_data(base, false, {"Kapsel","(Kapsel)","Dysarthrie_any"});

results = struct();

fprintf('\n--- Variant 1/6: primary ---\n');
results.primary = run_variant(data_primary, base, 'train', 2, 'arms', [0 1]);

fprintf('\n--- Variant 2/6: EMG ---\n');
results.emg = run_variant(data_emg, base, 'train', 2, 'arms', [0 1]);

fprintf('\n--- Variant 3/6: intraop-only ---\n');
results.intraop_only = run_variant(data_primary, base, 'train', 1, 'arms', [1]);

fprintf('\n--- Variant 4/6: postop-only ---\n');
results.postop_only = run_variant(data_primary, base, 'train', 0, 'arms', [0]);

fprintf('\n--- Variant 5/6: dysarthria ---\n');
results.dysarthria = run_variant(data_dysarth, base, 'train', 2, 'arms', [0 1]);

fprintf('\n--- Variant 6/6: mixed-effects (internal) ---\n');
results.mixed = run_variant(data_primary, base, 'train', 2, 'arms', [0 1], ...
                            'random_code', true);
end


function data = load_pam_data(base, useemg, SEtype)
% Loadpamdata + interpPAMdata + ApplyDiamWeightPAM once for a given (useemg,
% SEtype) combination.  Returns struct with d (table), wPAM, ov (overview).
s = base;
s.useemg = useemg;
s.SEtype = SEtype;
s.train  = 2;
s        = definemdlfm(setfield(s, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov]   = loadpamdata(s);
[PAM, s]           = interpPAMdata(PAMload, s);
PAM                = reshape(PAM, [], s.pamdata.nrun)';
wPAM               = ApplyDiamWeightPAM(PAM, s);
data.d    = d;
data.ov   = ov;
data.wPAM = wPAM;
data.s    = s;
end


function r = run_variant(data, base, varargin)
% Run LOOCV for one variant and return per-cohort stats.  Applicable cohort
% arms: 0 (postop held out), 1 (intraop held out), or both.  random_code
% appends "+ (1|Code)" to the GLME formula.
p = inputParser;
addParameter(p, 'train', 2);
addParameter(p, 'arms',  [0 1]);
addParameter(p, 'random_code', false);
parse(p, varargin{:});
train_val   = p.Results.train;
arms        = p.Results.arms;
random_code = p.Results.random_code;

r = default_row();
r.n_intraop = sum(data.d.cond == 0) / 14;
r.n_postop  = sum(data.d.cond == 1) / 14;

for test_val = arms(:)'
    s = data.s;
    s.train = train_val;
    s.test  = test_val;
    s       = definemdlfm(s);                         % rebuild formula
    if random_code
        % Append a patient-level intercept ON TOP of whatever random-effects
        % term definemdlfm already added (since the revision that is the
        % primary '(cond|hemID)', so the formula becomes
        % '(cond|hemID) + (1|Code)' -- the nested structure WP-B tested).
        %
        % Two things have to be set by hand because definemdlfm did not add
        % this term and therefore knows nothing about it:
        %  - hasRandomEffects: without it run_looAnalysis would fit WITHOUT
        %    FitMethod='Laplace' (invalid likelihood) and predict WITHOUT
        %    'Conditional', false (errors or misbehaves on a held-out
        %    patient's unseen Code level). This was wrong before the default
        %    flipped to '(cond|hemID)', which masked it.
        %  - marginalizeRE: marginalise_over_re supports only ONE grouping
        %    variable and now asserts on more, so the Gauss-Hermite step is
        %    switched off for this variant. Predictions therefore use the
        %    zero-random-effect ('Conditional', false) basis. That is the
        %    pre-WP-E behaviour and is acceptable here because this variant is
        %    an internal robustness check on the random-effects STRUCTURE, not
        %    a source of reported probabilities, Brier scores or calibration.
        s.fm = [s.fm, ' + (1|Code)'];
        s.hasRandomEffects = true;
        s.marginalizeRE    = false;
    end

    d_iter  = data.d;   ov_iter = data.ov;
    rng(42, 'twister');
    t0 = tic;
    fprintf('  test=%d ... ', test_val);
    [d_iter, ov_iter, ~, ~] = run_looAnalysis(d_iter, ov_iter, s, data.wPAM);
    [stats, ~, ov_iter] = mdl_stats(d_iter, ov_iter, s);

    if test_val == 0
        r.AUC_postop  = stats.AUC;
        r.COD_postop  = stats.R2 * 100;
        r.MAE_postop  = stats.MAE;
    elseif test_val == 1
        r.AUC_intraop = stats.AUC;
        r.COD_intraop = stats.R2 * 100;
        r.MAE_intraop = stats.MAE;
    end
    fprintf('AUC=%.3f COD=%.1f%% MAE=%.2f  [%.1fs]\n', ...
            stats.AUC, stats.R2*100, stats.MAE, toc(t0));
end

% Single-cohort variants: blank the non-applicable cohort's metrics so they
% export as empty cells in Excel (not 0, not NaN-as-number).
if isequal(arms, [0])
    r.n_intraop = NaN;  r.AUC_intraop = NaN;  r.COD_intraop = NaN;  r.MAE_intraop = NaN;
elseif isequal(arms, [1])
    r.n_postop  = NaN;  r.AUC_postop  = NaN;  r.COD_postop  = NaN;  r.MAE_postop  = NaN;
end
end


function r = default_row()
r = struct('n_intraop', NaN, 'n_postop', NaN, ...
           'AUC_intraop', NaN, 'AUC_postop', NaN, ...
           'COD_intraop', NaN, 'COD_postop', NaN, ...
           'MAE_intraop', NaN, 'MAE_postop', NaN);
end


function v = nanOrInt(x)
% Convert scalar to number for Excel (NaN → missing cell via writetable).
if isnan(x), v = NaN; else, v = round(x); end
end


function v = nanOrFmt(x)
% Pass through as numeric double; writetable writes NaN as empty cell.
v = x;
end


function check_pair(label, measured, expected, tol)
err = abs(measured - expected);
flag = '';
if err > tol, flag = '   ⚠ EXCEEDS TOLERANCE'; end
fprintf('  %-13s measured %7.3f  paper %7.3f  |Δ| = %.3f%s\n', ...
        label, measured, expected, err, flag);
if err > tol
    error(['supp_table2: primary model %s differs from paper by %.3f (tol %.2f) — halting.'], ...
          label, err, tol);
end
end
