% table1_demographics.m  —  Table 1 of the manuscript (cohort characteristics)
%
% Two-column summary (intraoperative cohort n = 42 vs. postoperative sub-cohort
% n = 11): n, age, sex, UPDRS-III (preoperative, medication OFF / ON), time
% between the two assessments, hemispheres, stimulation sites / contacts,
% electrode type, clinical and EMG motor-contraction thresholds.
% The postoperative sub-cohort is a subset of the intraoperative cohort.
%
% Sources (none redistributed, see README "Data availability"):
%   reference_data/PatTable_intraop.mat                         intraop cohort, clin_any / emg_any thresholds
%   reference_data/cohort_sex.csv                               pseudonymous code -> sex (m/f)
%   <DATA_ROOT>/ICPAM_EphysData_SDrive/ALL_Overview_Of_patients.xlsx
%       sheet eligible_intraop : age, electrode, UPDRS-III (header rows 1-2)
%       sheet eligible_postop  : date of operation, date of the postoperative assessment
%   <DATA_ROOT>/Ephys/TMSi/<code>/CRF_<code>.xlsx              postop motor / EMG thresholds (Kapsel-type)
%
% Notes (Stage A audit, 28 Oct 2026):
%   * "Hemispheres tested" is counted from the analysis data (80 intraoperative
%     hemispheres; four patients contributed one hemisphere). The manuscript
%     reports 79.
%   * Censored intraoperative sites (no contraction up to 7 mA, stored as Inf)
%     are excluded from the clinical threshold mean, as in Results 2.2.
%   * The time between assessments is computed from the dates in the overview
%     sheet, which are complete for only part of the sub-cohort; n is printed.
%
% Output: results/table1_demographics/table1_demographics.xlsx

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));

outDir = fullfile(repoRoot, 'results', 'table1_demographics');
if ~exist(outDir, 'dir'), mkdir(outDir); end

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');

%% 1. Cohort filters
s = load('PatTable_intraop.mat');
P = s.PatTable;
intraop_patients = string(unique(P.Patient, 'stable'));
n_intra          = numel(intraop_patients);

postop_patients  = get_postop_cohort_patients(pth_pamdata);
n_post           = numel(postop_patients);

fprintf('Intraop cohort: %d patients\n', n_intra);
fprintf('Postop sub-cohort: %d patients\n', n_post);
in_postop = ismember(postop_patients, intraop_patients);
fprintf('  (%d/%d postop patients are also in intraop cohort)\n', sum(in_postop), n_post);

%% 2. Demographics from ALL_Overview_Of_patients.xlsx (eligible_intraop sheet)
% Rows 1-2 are a two-level header (group | sub-header), data starts at row 3.
% Columns used: 1 = Code, 4 = Age, 8 = Electrode, plus the UPDRS columns
% found by their header text.
demo_file = fullfile(DATA_ROOT, 'ICPAM_EphysData_SDrive', 'ALL_Overview_Of_patients.xlsx');
raw = readcell(demo_file, 'Sheet', 'eligible_intraop');

r1 = string(raw(1,:)); r2 = string(raw(2,:)); r1(ismissing(r1)) = ""; r2(ismissing(r2)) = "";
grp = r1; for k = 2:numel(grp), if grp(k) == "" && r2(k) ~= "", grp(k) = grp(k-1); end, end
hdr = strtrim(grp + " | " + r2);
col_updrs_off = find(hdr == "UPDRS Evaluation | MED OFF", 1);
col_updrs_on  = find(hdr == "UPDRS Evaluation | MED ON", 1);

isData = false(size(raw,1), 1);
for r = 1:size(raw,1)
    v = raw{r,1};
    isData(r) = ischar(v) || (isstring(v) && strlength(v)>0) || ...
                (iscellstr({v}) && ~isempty(v) && ~strcmp(v,''));
end
data_rows = find(isData);
if ~isempty(data_rows) && strcmpi(string(raw{data_rows(1),1}), "Code")
    data_rows(1) = [];
end

elig_codes = string(arrayfun(@(r) string(raw{r,1}), data_rows));
elig_age   = arrayfun(@(r) toscalar(raw{r,4}), data_rows);
elig_elec  = string(arrayfun(@(r) string(raw{r,8}), data_rows));
elig_off   = arrayfun(@(r) toscalar(raw{r,col_updrs_off}), data_rows);
elig_on    = arrayfun(@(r) toscalar(raw{r,col_updrs_on}),  data_rows);

T_demo = table(intraop_patients, nan(n_intra,1), repmat("(unknown)", n_intra, 1), nan(n_intra,1), nan(n_intra,1), ...
    'VariableNames', {'Code', 'Age', 'Electrode', 'UPDRS_OFF', 'UPDRS_ON'});
for i = 1:n_intra
    j = find(elig_codes == intraop_patients(i), 1);
    if ~isempty(j)
        T_demo.Age(i)       = elig_age(j);
        T_demo.Electrode(i) = elig_elec(j);
        T_demo.UPDRS_OFF(i) = elig_off(j);
        T_demo.UPDRS_ON(i)  = elig_on(j);
    end
end
missing_from_demo = setdiff(intraop_patients, elig_codes, 'stable');
if ~isempty(missing_from_demo)
    fprintf('  not in eligible_intraop sheet (age / UPDRS missing):\n');
    for i = 1:numel(missing_from_demo), fprintf('    %s\n', missing_from_demo(i)); end
end

T_demo.Electrode = canon_electrode(T_demo.Electrode);
% Postop sub-cohort: SenSight for all 11 patients (verified from the Lead-DBS
% reconstructions, reco.props.elmodel).
post_idx_demo = ismember(T_demo.Code, postop_patients);
T_demo.Electrode(post_idx_demo) = "Medtronic SenSight (B33005)";

%% 3. Sex from reference_data/cohort_sex.csv (pseudonymous code -> m/f)
sex_file = fullfile(repoRoot, 'reference_data', 'cohort_sex.csv');
T_sex = readtable(sex_file, 'TextType', 'string');
T_demo.Gender = strings(height(T_demo), 1);
for i = 1:height(T_demo)
    j = find(T_sex.Code == T_demo.Code(i), 1);
    if isempty(j), T_demo.Gender(i) = "?"; fprintf('  no sex entry for %s\n', T_demo.Code(i));
    else, T_demo.Gender(i) = lower(T_sex.Sex(j));
    end
end

%% 4. Time between surgery and the postoperative assessment (eligible_postop sheet)
rawP = readcell(demo_file, 'Sheet', 'eligible_postop');
h1 = string(rawP(1,:)); h1(ismissing(h1)) = "";
cC = find(h1 == "Code", 1); cT = find(h1 == "Termin in SAP", 1); cO = find(h1 == "Date of Operation", 1);
codesP = string(rawP(2:end, cC)); codesP(ismissing(codesP)) = "";
rp = find(ismember(codesP, postop_patients)) + 1;
tAss = arrayfun(@(r) todate(rawP{r,cT}), rp); tOp = arrayfun(@(r) todate(rawP{r,cO}), rp);
months_between = double(calmonths(between(tOp, tAss, 'months')));
months_between = months_between(~isnan(months_between) & ~isnat(tAss) & ~isnat(tOp));
fprintf('Time between assessments: dated pairs for %d of %d postop patients\n', numel(months_between), n_post);

%% 5. Postop thresholds (motor: Kapsel-type only;  EMG: all contacts)
% Bin-midpoint convention: subtract 0.05 from the CRF-recorded threshold
% to match the analysis pipeline's overview.ClinAny.
postop_motor_thresh = [];
postop_emg_thresh   = [];
for k = 1:n_post
    p = postop_patients(k);
    try
        cd_ = TMSiAnalysis_loadclindata(char(p), pth_clindata);
    catch ME
        warning('CRF load failed for %s: %s', p, ME.message);
        continue
    end
    for r = 1:height(cd_)
        ttype = string(cd_.Type(r));
        if ismember(ttype, ["Kapsel","(Kapsel)"])
            t = cd_.mA_thresh_clinany(r);
            if isfinite(t), postop_motor_thresh(end+1) = t - 0.05; end %#ok<SAGROW>
        end
        e = cd_.mA_thresh_EMG_HFSany(r);
        if isfinite(e), postop_emg_thresh(end+1) = e - 0.05; end %#ok<SAGROW>
    end
end

%% 6. Per-cohort sub-tables
intra_idx = ismember(T_demo.Code, intraop_patients);
post_idx  = ismember(T_demo.Code, postop_patients);
T_intra = T_demo(intra_idx, :);
T_post  = T_demo(post_idx,  :);

% Analysis set: stimulation sites with a recorded clinical threshold (n = 352).
% Bin-midpoint convention (PatTable raw value - 0.25) matches overview.ClinAny.
% Censored sites (Inf: no contraction up to 7 mA) are excluded from the means.
P_kept = P(~isnan(P.clin_any), :);
intra_motor_thresh = P_kept.clin_any(isfinite(P_kept.clin_any)) - 0.25;
intra_emg_thresh   = P_kept.emg_any(isfinite(P_kept.emg_any)) - 0.25;

intra_hemis = numel(unique(strcat(string(P_kept.Patient), string(P_kept.Hemisphere)), 'stable'));
intra_traj  = height(P_kept);
post_hemis    = 2 * n_post;          % every postop patient was tested bilaterally
post_contacts = 16 * n_post;         % 8 contacts x 2 sides per patient

%% 7. Build output table
T_out = cell2table( ...
    [{'n', n_intra, n_post}; ...
     {'Age (years), mean ± SD', fmt_msd(T_intra.Age), fmt_msd(T_post.Age)}; ...
     {'Sex (m/f)', sex_str(T_intra.Gender), sex_str(T_post.Gender)}; ...
     {'UPDRS-III OFF (preoperative), mean ± SD', fmt_msd_n(T_intra.UPDRS_OFF), fmt_msd_n(T_post.UPDRS_OFF)}; ...
     {'UPDRS-III ON (preoperative), mean ± SD',  fmt_msd_n(T_intra.UPDRS_ON),  fmt_msd_n(T_post.UPDRS_ON)}; ...
     {'Time between assessments (months), mean ± SD', '—', fmt_msd_n(months_between)}; ...
     {'Hemispheres tested (n)', intra_hemis, post_hemis}; ...
     {'Stimulation sites / contacts (n)', intra_traj, post_contacts}; ...
     {'Sites / contacts with motor contraction (n)', numel(intra_motor_thresh), numel(postop_motor_thresh)}; ...
     {'Electrode type', 'intraoperative macroelectrode', uniq_join(T_post.Electrode)}; ...
     {'Implanted lead (intraop cohort)', uniq_join(T_intra.Electrode), uniq_join(T_post.Electrode)}; ...
     {'Motor threshold, clinical (mA), mean ± SD', fmt_msd(intra_motor_thresh), fmt_msd(postop_motor_thresh)}; ...
     {'Motor threshold, EMG (mA), mean ± SD',      fmt_msd(intra_emg_thresh),   fmt_msd(postop_emg_thresh)}], ...
    'VariableNames', {'Item', 'Intraop_cohort', 'Postop_subcohort'});

fprintf('\n');
disp(T_out);

xlsxPath = fullfile(outDir, 'table1_demographics.xlsx');
if exist(xlsxPath,'file'), delete(xlsxPath); end
writetable(T_out, xlsxPath);
writetable(T_out, fullfile(outDir, 'table1_demographics.csv'));
fprintf('\nWrote %s\n', xlsxPath);

n_age_intra = sum(~isnan(T_intra.Age));
fprintf('\nFootnotes:\n');
fprintf(' - The postoperative sub-cohort is a subset of the intraoperative cohort.\n');
if n_age_intra < n_intra
    fprintf(' - Age available for %d/%d intraop patients (missing from the source file: %s).\n', ...
        n_age_intra, n_intra, strjoin(missing_from_demo, ', '));
end
fprintf(' - UPDRS-III available for %d (OFF) / %d (ON) intraop and %d / %d postop patients.\n', ...
    sum(~isnan(T_intra.UPDRS_OFF)), sum(~isnan(T_intra.UPDRS_ON)), sum(~isnan(T_post.UPDRS_OFF)), sum(~isnan(T_post.UPDRS_ON)));


%% ── helpers ───────────────────────────────────────────────────────────────
function s = fmt_msd(x)
x = x(:);
x = x(~isnan(x));
if isempty(x), s = '—'; return; end
s = sprintf('%.1f ± %.1f', mean(x), std(x));
end

function s = fmt_msd_n(x)
x = x(:);
x = x(~isnan(x));
if isempty(x), s = '—'; return; end
s = sprintf('%.1f ± %.1f (n = %d)', mean(x), std(x), numel(x));
end

function s = sex_str(g)
n_m = sum(g == "m");
n_f = sum(g == "f");
n_q = sum(g == "?");
if n_q > 0
    s = sprintf('%d / %d  (?: %d)', n_m, n_f, n_q);
else
    s = sprintf('%d / %d', n_m, n_f);
end
end

function s = uniq_join(x)
u = unique(x);
u = u(strlength(u) > 0);
s = strjoin(u, '; ');
end

function v = toscalar(x)
% readcell can return numeric, char, or missing; normalise to double
if isnumeric(x) && isscalar(x), v = double(x);
elseif isempty(x) || (iscell(x) && isempty(x{1})), v = NaN;
elseif ismissing(x), v = NaN;
elseif ischar(x) || isstring(x)
    t = regexp(string(x), '-?\d+([.,]\d+)?', 'match', 'once');
    if isempty(t), v = NaN; else, v = str2double(strrep(t, ',', '.')); end
else, v = NaN;
end
end

function dt = todate(c)
dt = NaT;
try
    if isdatetime(c), dt = c;
    elseif isnumeric(c) && isscalar(c) && c > 10000, dt = datetime(c, 'ConvertFrom', 'excel');
    elseif ischar(c) || isstring(c), dt = datetime(string(c), 'InputFormat', 'dd.MM.yyyy');
    end
catch
end
end

function out = canon_electrode(in)
% Map free-text electrode strings to a small set of canonical model names.
in  = string(in);
out = repmat("(unknown)", size(in));
for i = 1:numel(in)
    s = lower(in(i));
    if contains(s, "sensight") || contains(s, "percept/sensight")
        out(i) = "Medtronic SenSight (B33005)";
    elseif contains(s, "percept") || contains(s, "3389")
        out(i) = "Medtronic 3389 / Percept";
    elseif contains(s, "cartesia")
        out(i) = "Boston Scientific Cartesia (directional)";
    elseif contains(s, "vercise") && contains(s, "direct")
        out(i) = "Boston Scientific Vercise (directional)";
    elseif contains(s, "boston") || contains(s, "ringel")
        out(i) = "Boston Scientific Vercise (ring)";
    elseif strlength(s) <= 2 || s == "n"
        out(i) = "(unknown)";
    else
        out(i) = in(i);
    end
end
end
