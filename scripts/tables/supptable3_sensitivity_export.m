% supptable3_sensitivity_export.m  —  Supplementary Table 3 in the manuscript layout
%
% Assembles the sensitivity-analysis table from saved bootstrap results and
% writes it in the layout of the submitted Supplementary Table 3 (one row per
% model variant; AUC, COD and MAE for the intraoperative and postoperative
% cohorts), with each cell formatted as "estimate (95% CI lo to hi)" so the
% values can be pasted into the Word table.
%
% Sources (all hemisphere-level BCa bootstraps, B = 5000):
%   results/supptable3_sensitivity/supptable3_sensitivity_bootstrap.mat   (supptable3_sensitivity_bootstrap.m)
%       primary, EMG-derived thresholds, intraop-only, postop-only,
%       dysarthria-extended endpoint, added patient-level random intercept
%   supp_wpd_truncation_bootstrap_results_mre.mat  (wpd_truncation_bootstrap.m)
%       fixed-effects-only model (full_fixed) and truncated outcome
%       (trunc_condhem; AUC computed on that construction's own risk set)
%
% Outputs (results/supptable3_sensitivity/):
%   supptable3_formatted.csv   — manuscript layout, formatted text cells (semicolon-delimited)
%   supptable3_formatted.xlsx  — same, every cell stored as text
%   supptable3_long.csv        — numeric long format (variant, cohort, metric, est, lo, hi)
%
% Usage:  run setupPath; run scripts/supptable3_export

clearvars;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
outDir = fullfile(repoRoot, 'results', 'supptable3_sensitivity');

A = load(fullfile(outDir, 'supptable3_sensitivity_bootstrap.mat'), 'CI'); CI = A.CI;
W = load(fullfile(ckDir, 'supp_wpd_truncation_bootstrap_results_mre.mat'), 'MARGT'); M = W.MARGT;

% rows: label, source ('ci' | 'wpd'), key
rows = { ...
    'Primary model (clinical thresholds)',                     'ci',  'primary'; ...
    'EMG-derived thresholds',                                  'ci',  'emg'; ...
    'Intraop-only model',                                      'ci',  'intraop_only'; ...
    'Postop-only model',                                       'ci',  'postop_only'; ...
    'Dysarthria-extended endpoint',                            'ci',  'dysarthria'; ...
    'Added patient-level random intercept',                    'ci',  'mixed'; ...
    'Fixed effects only (no hemisphere random intercept)',     'wpd', 'full_fixed'; ...
    'Truncated outcome (observed responses only)',             'wpd', 'trunc_condhem'};
metrics = {'AUC', 3; 'COD', 1; 'MAE', 2};          % name, decimals
cohorts = {'intraop', 'postop'};

long = {}; fmt = cell(size(rows, 1), 1 + 6);
for r = 1:size(rows, 1)
    fmt{r, 1} = rows{r, 1}; c = 1;
    for m = 1:3
        for k = 1:2
            c = c + 1;
            if strcmp(rows{r, 2}, 'ci')
                sel = strcmp(CI.variant, rows{r, 3}) & strcmp(CI.cohort, cohorts{k}) & strcmp(CI.metric, metrics{m, 1});
                if ~any(sel), fmt{r, c} = '-'; continue; end
                est = CI.estimate(sel); lo = CI.bca_lo(sel); hi = CI.bca_hi(sel);
            else
                sel = strcmp(M.cell, [rows{r, 3} '_' cohorts{k}]) & strcmp(M.metric, metrics{m, 1});
                if ~any(sel), fmt{r, c} = '-'; continue; end
                est = M.est(sel); lo = M.bca_lo(sel); hi = M.bca_hi(sel);
            end
            d = metrics{m, 2};
            fmt{r, c} = sprintf(['%.' num2str(d) 'f (%.' num2str(d) 'f to %.' num2str(d) 'f)'], est, lo, hi);
            long(end+1, :) = {rows{r, 1}, cohorts{k}, metrics{m, 1}, est, lo, hi}; %#ok<AGROW>
        end
    end
end

Tf = cell2table(fmt, 'VariableNames', {'Model_variant', 'AUC_intraop', 'AUC_postop', 'COD_intraop', 'COD_postop', 'MAE_intraop', 'MAE_postop'});
Tl = cell2table(long, 'VariableNames', {'variant', 'cohort', 'metric', 'estimate', 'ci_lower', 'ci_upper'});
% Semicolon-delimited CSV so a German-locale Excel opens it in columns without
% re-parsing the cells (comma-delimited CSV turned "0.946" into "0946"); the
% xlsx stores every cell as text for the same reason.
writetable(Tf, fullfile(outDir, 'supptable3_formatted.csv'), 'Delimiter', ';', 'QuoteStrings', true);
xlsxPath = fullfile(outDir, 'supptable3_formatted.xlsx'); if exist(xlsxPath, 'file'), delete(xlsxPath); end
writetable(Tf, xlsxPath);
writetable(Tl, fullfile(outDir, 'supptable3_long.csv'));
disp(Tf);
fprintf('Wrote %s\n', fullfile(outDir, 'supptable3_formatted.csv'));
