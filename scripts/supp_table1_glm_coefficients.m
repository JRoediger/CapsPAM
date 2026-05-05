% supp_table1_glm_coefficients.m  —  Supplementary Table 1 (NPJ Digital Medicine)
%
% Extracts the full fixed-effect parameter estimates of the joint GLME
% (logit link, binomial distribution) fitted on all available observations
% across both cohorts, and writes them as a CSV for Supplementary Table 1.
%
% The model is identical to the one used in scripts/run_all.m §7 (the final
% full-data fit that backs trained_model.mat) — it is re-fitted here for a
% self-contained script, but the estimates are deterministic given the seed.
%
% Formula (after PCA reduction):
%   ClinAny ~ cond * Amplitude
%           + cond * PCAtract_1 + cond * PCAtract_2
%           + cond * PCAtract_3 + cond * PCAtract_4
%
% MATLAB expands each cond * X term into X + cond + cond:X, giving 12
% fixed-effect parameters:
%   (Intercept), cond, Amplitude, PCAtract_{1..4}, cond:Amplitude,
%   cond:PCAtract_{1..4}
% They are reordered below to match the manuscript's preferred row ordering.

clearvars; close all; clc;

%% 0. Paths + seed
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir = fullfile(repoRoot, 'results', 'supp_table1');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Settings (mirrors scripts/run_all.m)
DATA_ROOT              = 'F:\IC-PAM\OGER_Analyse\Data';
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca      = true;
settings.ncomp         = 4;
settings.SEtype        = {"Kapsel", "(Kapsel)"};
settings.useemg        = false;
settings.train         = 2;
settings.n.intra       = 5054;
settings.n.post        = 2576;
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 2. Data pipeline + final GLME fit on all data
s = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d, PAMload, ~]    = loadpamdata(s);
[PAM, s]           = interpPAMdata(PAMload, s);
PAM                = reshape(PAM, [], s.pamdata.nrun)';
wPAM               = ApplyDiamWeightPAM(PAM, s);

[wPAMpca, ~] = applypcaonpam(wPAM, s);
for k = 1:s.ncomp
    d.(['PCAtract_', num2str(k)]) = wPAMpca(:, k);
end
train = d(d.cond ~= s.train, :);
glme  = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial');

%% 3. Extract fixed effects and map to manuscript row ordering
C    = glme.Coefficients;                                     % MATLAB dataset
names_internal = cellstr(C.Name);
estim  = C.Estimate;  se = C.SE;  zval = C.tStat;
pval   = C.pValue;    lo = C.Lower;  hi = C.Upper;

% Internal MATLAB name → manuscript label
map = containers.Map( ...
  {'(Intercept)','Amplitude','PCAtract_1','PCAtract_2','PCAtract_3','PCAtract_4', ...
   'cond','Amplitude:cond','cond:PCAtract_1','cond:PCAtract_2', ...
   'cond:PCAtract_3','cond:PCAtract_4'}, ...
  {'Intercept','Amplitude','PC1','PC2','PC3','PC4', ...
   'Condition (postop vs intraop)','Amplitude × Condition', ...
   'PC1 × Condition','PC2 × Condition','PC3 × Condition','PC4 × Condition'});

% Manuscript-preferred order
ordered_internal = {'(Intercept)','Amplitude','PCAtract_1','PCAtract_2', ...
    'PCAtract_3','PCAtract_4','cond','Amplitude:cond', ...
    'cond:PCAtract_1','cond:PCAtract_2','cond:PCAtract_3','cond:PCAtract_4'};

rows = cell(numel(ordered_internal), 1);
for i = 1:numel(ordered_internal)
    nm = ordered_internal{i};
    idx = find(strcmp(names_internal, nm), 1);
    if isempty(idx)
        % Try swapping the : order (MATLAB sometimes emits cond:Amplitude
        % instead of Amplitude:cond depending on term construction).
        if contains(nm, ':')
            parts = strsplit(nm, ':');
            alt   = strjoin(fliplr(parts), ':');
            idx   = find(strcmp(names_internal, alt), 1);
        end
    end
    if isempty(idx)
        error('supp_table1: coefficient "%s" not found in model.', nm);
    end
    rows{i} = {map(nm), estim(idx), se(idx), zval(idx), pval(idx), lo(idx), hi(idx)};
end

T = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'term','estimate','std_error','z_value','p_value','ci_lower','ci_upper'});

%% 4. Formatted display (and string-formatted p-values for the CSV)
p_str = strings(height(T), 1);
for i = 1:height(T)
    if T.p_value(i) < 0.001
        p_str(i) = "<0.001";
    else
        p_str(i) = sprintf('%.3f', T.p_value(i));
    end
end
Tout = T;
Tout.estimate  = round(T.estimate,  3);
Tout.std_error = round(T.std_error, 3);
Tout.z_value   = round(T.z_value,   2);
Tout.ci_lower  = round(T.ci_lower,  3);
Tout.ci_upper  = round(T.ci_upper,  3);
Tout.p_value   = p_str;   % replace numeric column with formatted string

fprintf('\n=== Supplementary Table 1: Joint GLM coefficients ===\n');
disp(Tout);

% Write both .xlsx (manuscript-safe under German-locale Word — numeric cells
% stay numeric on paste) and .csv (git-diffable, locale-neutral for scripts).
xlsxPath = fullfile(outDir, 'supp_table1_glm_coefficients.xlsx');
csvPath  = fullfile(outDir, 'supp_table1_glm_coefficients.csv');
if exist(xlsxPath, 'file'), delete(xlsxPath); end   % avoid appending to stale sheet
writetable(Tout, xlsxPath);
writetable(Tout, csvPath);
fprintf('Wrote %s\n', xlsxPath);
fprintf('Wrote %s\n', csvPath);

%% 5. Sanity checks
fprintf('\n--- Fit diagnostics (for console, not in CSV) ---\n');
fprintf('  n observations : %d  (paper: 7261)\n', glme.NumObservations);
fprintf('  Log-likelihood : %.2f\n', glme.LogLikelihood);
fprintf('  AIC            : %.2f\n', glme.ModelCriterion.AIC);
fprintf('  BIC            : %.2f\n', glme.ModelCriterion.BIC);

if height(Tout) ~= 12
    error('supp_table1: expected 12 rows, got %d.', height(Tout));
end
if glme.NumObservations ~= 7261
    warning('supp_table1: n = %d, does not match paper value 7261.', glme.NumObservations);
end
exceed = find(T.p_value >= 0.001);
if ~isempty(exceed)
    warning('supp_table1: p-value not < 0.001 for:');
    for i = exceed(:)'
        fprintf('    %-35s p = %.4g\n', T.term{i}, T.p_value(i));
    end
else
    fprintf('  All 12 terms p < 0.001 (matches manuscript Sec 3.3).\n');
end
