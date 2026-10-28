% supptable1_glm_coefficients.m  —  Supplementary Table 1 (NPJ Digital Medicine)
%
% Extracts the full fixed-effect parameter estimates of the joint GLME
% (logit link, binomial distribution) fitted on all available observations
% across both cohorts, and writes them as a CSV for Supplementary Table 1.
%
% The model is identical to the one used in scripts/main/run_all.m §7 (the final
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
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir = fullfile(repoRoot, 'results', 'supptable1_glm_coefficients');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Settings (mirrors scripts/main/run_all.m)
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
% FitMethod='Laplace' is required whenever a random-effects term is
% present (the default MPL gives a pseudo-likelihood, so its
% log-likelihood/AIC/BIC are not comparable and PL can fail to
% converge on binary data). Mirrors run_looAnalysis.m.
if s.hasRandomEffects
    glme = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial', ...
        'FitMethod', 'Laplace');
else
    glme = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial');
end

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

%% 4b. Random-effects covariance parameters, appended as extra rows (SE, z, p blank)
% (cond|hemID): condition-specific random intercepts per hemisphere -> SD for
% the intraoperative and postoperative condition and their correlation.
if s.hasRandomEffects
    [~, ~, reStats] = covarianceParameters(glme);
    R = reStats{1};
    reRows = {};
    for i = 1:height(R)
        if strcmp(char(R.Type(i)), 'std')
            lab = local_re_label(char(R.Name1(i)));
        else
            lab = 'Correlation between hemisphere offset and hemisphere condition shift';
        end
        reRows(end+1, :) = {lab, round(R.Estimate(i), 3), NaN, NaN, "", round(R.Lower(i), 3), round(R.Upper(i), 3)}; %#ok<AGROW>
    end
    Tre = cell2table(reRows, 'VariableNames', Tout.Properties.VariableNames);
    Tout = [Tout; Tre];
    fprintf('\nRandom-effects covariance parameters (raw):\n'); disp(R);
    s1 = R.Estimate(strcmp(R.Type, 'std') & strcmp(R.Name1, '(Intercept)'));
    s2 = R.Estimate(strcmp(R.Type, 'std') & strcmp(R.Name1, 'cond'));
    rho = R.Estimate(strcmp(R.Type, 'corr'));
    if ~isempty(s1) && ~isempty(s2) && ~isempty(rho)
        sPost = sqrt(s1^2 + s2^2 + 2*rho*s1*s2);
        rIP   = (s1^2 + rho*s1*s2) / (s1*sPost);
        fprintf('Implied postoperative between-hemisphere SD: %.3f; implied correlation of intraop and postop hemisphere offsets: %.3f\n', sPost, rIP);
    end
end
fprintf('\n=== Supplementary Table 1: Joint GLM coefficients ===\n');
disp(Tout);

% Write both .xlsx (manuscript-safe under German-locale Word — numeric cells
% stay numeric on paste) and .csv (git-diffable, locale-neutral for scripts).
xlsxPath = fullfile(outDir, 'supptable1_glm_coefficients.xlsx');
csvPath  = fullfile(outDir, 'supptable1_glm_coefficients.csv');
if exist(xlsxPath, 'file'), delete(xlsxPath); end   % avoid appending to stale sheet
writetable(Tout, xlsxPath);
writetable(Tout, csvPath);

% Text-only copies for pasting into Word from a German-locale Excel: every
% number is pre-formatted as a string (dots kept), blanks for the
% random-effects rows; CSV is semicolon-delimited so Excel does not re-parse.
Ttxt = Tout;
Ttxt.estimate  = local_fmt(Tout.estimate,  3);
Ttxt.std_error = local_fmt(Tout.std_error, 3);
Ttxt.z_value   = local_fmt(Tout.z_value,   2);
Ttxt.ci_lower  = local_fmt(Tout.ci_lower,  3);
Ttxt.ci_upper  = local_fmt(Tout.ci_upper,  3);
Ttxt.p_value   = cellstr(Tout.p_value);
Ttxt.ci_95 = strcat(Ttxt.ci_lower, {' to '}, Ttxt.ci_upper);
Ttxt.ci_95(strcmp(Ttxt.ci_lower, '')) = {''};
txtXlsx = fullfile(outDir, 'supptable1_glm_coefficients_text.xlsx');
txtCsv  = fullfile(outDir, 'supptable1_glm_coefficients_text.csv');
if exist(txtXlsx, 'file'), delete(txtXlsx); end
writetable(Ttxt, txtXlsx);
writetable(Ttxt, txtCsv, 'Delimiter', ';', 'QuoteStrings', true);
fprintf('Wrote %s\n', txtXlsx);
fprintf('Wrote %s\n', txtCsv);
fprintf('Wrote %s\n', xlsxPath);
fprintf('Wrote %s\n', csvPath);

%% 5. Sanity checks
fprintf('\n--- Fit diagnostics (for console, not in CSV) ---\n');
fprintf('  n observations : %d  (paper: 7261)\n', glme.NumObservations);
fprintf('  Log-likelihood : %.2f\n', glme.LogLikelihood);
fprintf('  AIC            : %.2f\n', glme.ModelCriterion.AIC);
fprintf('  BIC            : %.2f\n', glme.ModelCriterion.BIC);

if height(T) ~= 12
    error('supp_table1: expected 12 fixed-effect rows, got %d.', height(T));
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

%% ---- local functions ----
function c = local_fmt(v, d)
c = arrayfun(@(x) sprintf(['%.' num2str(d) 'f'], x), v, 'UniformOutput', false);
c(isnan(v)) = {''};
end

function lab = local_re_label(nm)
% (cond|hemID) with numeric cond: '(Intercept)' = random intercept in the
% intraoperative condition, 'cond' = random slope of the condition effect
% (postoperative minus intraoperative), both per hemisphere.  With a
% categorical cond MATLAB would name the columns 'cond_0' / 'cond_1'.
switch nm
    case '(Intercept)', lab = 'Between-hemisphere SD of the baseline offset (intraoperative)';
    case 'cond',        lab = 'Between-hemisphere SD of the condition shift (intraoperative to postoperative)';
    case 'cond_0',      lab = 'Between-hemisphere SD of the baseline offset (intraoperative)';
    case 'cond_1',      lab = 'Between-hemisphere SD of the baseline offset (postoperative)';
    otherwise,          lab = nm;
end
end
