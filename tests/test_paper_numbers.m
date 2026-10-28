% test_paper_numbers.m  —  Check the regenerated tables against the manuscript's headline numbers
%
% Reads the csv outputs of the table and figure scripts and compares the values
% quoted in the revised manuscript (October 2026). Run after
%   scripts/tables/supptable2_ablation.m, scripts/tables/supptable3_sensitivity_export.m,
%   scripts/figures/fig5_mapping.m, scripts/figures/suppfig4_localization.m,
%   scripts/figures/suppfig3_agreement.m, scripts/figures/suppfig5_pca_selection.m,
%   scripts/tables/supptable1_glm_coefficients.m.
% Prints one line per check and errors at the end if any check failed.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
R = fullfile(repoRoot, 'results');
fails = 0;

%% Suppl. Table 2a / Results 2.3, 2.4, 2.6 (ablation table, long format)
T = readtable(fullfile(R, 'supptable2_ablation', 'supptable2_ablation.csv'), 'TextType', 'string');
pick = @(coh, model, metric) T(T.cohort == coh & T.model == model & T.metric == metric, :);
chk = { % label, row, column, expected, tolerance
 'postop PAM AUC',          pick("postop","Ten-segment PAM","AUC"),  'est', 0.973, 5e-4
 'postop PAM AUC lo',       pick("postop","Ten-segment PAM","AUC"),  'lo',  0.957, 5e-4
 'postop PAM COD %',        pick("postop","Ten-segment PAM","COD"),  'est', 38.3,  0.05
 'postop PAM COD lo',       pick("postop","Ten-segment PAM","COD"),  'lo',  9.3,   0.05
 'postop PAM MAE',          pick("postop","Ten-segment PAM","MAE"),  'est', 0.59,  5e-3
 'postop PAM MAE hi',       pick("postop","Ten-segment PAM","MAE"),  'hi',  0.74,  5e-3
 'intraop PAM AUC',         pick("intraop","Ten-segment PAM","AUC"), 'est', 0.946, 5e-4
 'intraop PAM COD %',       pick("intraop","Ten-segment PAM","COD"), 'est', 31.6,  0.05
 'intraop PAM MAE',         pick("intraop","Ten-segment PAM","MAE"), 'est', 0.83,  5e-3
 'intraop PAM MAE hi',      pick("intraop","Ten-segment PAM","MAE"), 'hi',  0.92,  5e-3
 'postop amplitude-only AUC', pick("postop","Amplitude only","AUC"), 'est', 0.93,  5e-3
 'postop dCOD vs rotation', pick("postop","Rotation","COD"),         'delta', 42.6, 0.05
 'postop dCOD vs distance', pick("postop","Ten-segment distance","COD"), 'delta', 11.2, 0.05
 'postop dCOD vs VTA',      pick("postop","Ten-segment VTA","COD"),  'delta', 12.7, 0.05
 'postop dCOD vs field',    pick("postop","Ten-segment electric field","COD"), 'delta', 9.8, 0.05
 'postop dAUC vs VTA',      pick("postop","Ten-segment VTA","AUC"),  'delta', 0.018, 5e-4
 'postop ranking PAM %',    pick("postop","Ten-segment PAM","Ranking"), 'est', 86.4, 0.05
 'postop ranking rotation %', pick("postop","Rotation","Ranking"),   'est', 81.8, 0.05
 'postop ranking distance %', pick("postop","Ten-segment distance","Ranking"), 'est', 84.1, 0.05
 'intraop distance AUC',    pick("intraop","Ten-segment distance","AUC"), 'est', 0.958, 5e-4
 'intraop dAUC vs distance', pick("intraop","Ten-segment distance","AUC"), 'delta', -0.011, 5e-4
 'intraop dBSS vs distance', pick("intraop","Ten-segment distance","BSS"), 'delta', -0.045, 5e-4
 'postop BSS PAM',          pick("postop","Ten-segment PAM","BSS"),  'est', 0.744, 5e-4
 'intraop BSS PAM',         pick("intraop","Ten-segment PAM","BSS"), 'est', 0.627, 5e-4
};
for i = 1:size(chk, 1), fails = fails + check(chk{i,1}, chk{i,2}.(chk{i,3}), chk{i,4}, chk{i,5}); end

%% Suppl. Table 3 / Results 2.7
S = readtable(fullfile(R, 'supptable3_sensitivity', 'supptable3_long.csv'), 'TextType', 'string');
getv = @(v, c, m) S.estimate(contains(S.variant, v) & S.cohort == c & S.metric == m);
fails = fails + check('EMG postop COD',      getv("EMG", "postop", "COD"),   30.5, 0.05);
fails = fails + check('EMG intraop COD',     getv("EMG", "intraop", "COD"),  26.7, 0.05);
fails = fails + check('truncated postop AUC', getv("Truncated", "postop", "AUC"),  0.895, 5e-4);
fails = fails + check('truncated intraop AUC', getv("Truncated", "intraop", "AUC"), 0.849, 5e-4);
fails = fails + check('dysarthria postop COD', getv("Dysarthria", "postop", "COD"), 36.0, 0.05);
fails = fails + check('fixed effects postop COD', getv("Fixed", "postop", "COD"), 35.3, 0.05);

%% Fig. 5 / Results 2.8
F = readtable(fullfile(R, 'fig5_mapping', 'fig5_statistics_postop.csv'), 'TextType', 'string');
fails = fails + check('coef VIII',  F.coefficient(F.segment == "VIII"), 0.31, 5e-3);
fails = fails + check('coef IX',    F.coefficient(F.segment == "IX"),   0.35, 5e-3);
fails = fails + check('coef X',     F.coefficient(F.segment == "X"),    0.21, 5e-3);
fails = fails + check('activation II %', F.mean_activation_pct(F.segment == "II"), 25, 0.5);
fails = fails + check('activation X %',  F.mean_activation_pct(F.segment == "X"),  1,  0.5);

%% Suppl. Fig. 3 and 4 / Results 2.2
A = readtable(fullfile(R, 'suppfig3_agreement', 'suppfig3_statistics.csv'), 'TextType', 'string');
fails = fails + check('r intraop', A.r(A.cohort == "intraop"), 0.82, 5e-3);
fails = fails + check('r postop',  A.r(A.cohort == "postop"),  0.89, 5e-3);
fails = fails + check('bias intraop', A.bias(A.cohort == "intraop"), 0.37, 5e-3);
fails = fails + check('bias postop',  A.bias(A.cohort == "postop"),  0.26, 5e-3);
L = readtable(fullfile(R, 'suppfig4_localization', 'suppfig4_statistics.csv'), 'TextType', 'string');
fails = fails + check('median mm', L.median_mm(L.group == "all"), 1.08, 5e-3);
fails = fails + check('IQR lo',    L.iqr_lo_mm(L.group == "all"), 0.74, 5e-3);
fails = fails + check('IQR hi',    L.iqr_hi_mm(L.group == "all"), 1.45, 5e-3);
fails = fails + check('n hemispheres', L.n(L.group == "all"), 84, 0);

%% Suppl. Fig. 5 / Results 2.3
V = readtable(fullfile(R, 'suppfig5_pca_selection', 'suppfig5_statistics.csv'));
fails = fails + check('cumulative variance k=4 %', V.cumulative_variance(V.k == 4), 98.0, 0.05);
fails = fails + check('variance k=8..10 %', sum(V.per_PC_variance(V.k >= 8)), 0.4, 0.05);

%% Suppl. Table 1
C = readtable(fullfile(R, 'supptable1_glm_coefficients', 'supptable1_glm_coefficients.csv'), 'TextType', 'string');
fails = fails + check('Amplitude coef', C.estimate(C.term == "Amplitude"), 1.878, 5e-4);
fails = fails + check('PC2 coef',       C.estimate(C.term == "PC2"), -0.11, 5e-4);
fails = fails + check('Condition coef', C.estimate(contains(C.term, "Condition (")), 2.229, 5e-4);

fprintf('\n');
if fails > 0, error('test_paper_numbers: %d check(s) failed', fails); end
fprintf('test_paper_numbers: all checks passed\n');

function f = check(label, value, expected, tol)
value = double(value);
if isempty(value), fprintf('  FAIL  %-28s (no value)\n', label); f = 1; return; end
value = value(1);
ok = abs(value - expected) <= tol + 1e-12;
if ok, fprintf('  ok    %-28s %g (expected %g)\n', label, value, expected); f = 0;
else,  fprintf('  FAIL  %-28s %g (expected %g, tol %g)\n', label, value, expected, tol); f = 1;
end
end
