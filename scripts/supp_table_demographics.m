% supp_table_demographics.m  —  Cohort overview table for the manuscript
%
% Two-column summary (Intraoperative cohort n=42 vs. Postoperative sub-cohort
% n=11) covering: n, age (mean ± SD), sex (m/f), hemispheres, stimulation
% sites/contacts, electrode type, mean motor-contraction threshold.
%
% The postoperative sub-cohort is a subset of the intraoperative cohort.
%
% Sources:
%   reference_data/PatTable_intraop.mat                                — intraop cohort + clin_any thresholds
%   F:/.../ICPAM_EphysData_SDrive/ALL_Overview_Of_patients.xlsx        — age, electrode
%   reference_data/Pats.xlsx                                            — gender
%   F:/.../Ephys/TMSi/<patient>/CRF_<patient>.xlsx                     — postop motor thresholds (Kapsel-type)

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

outDir = fullfile(repoRoot, 'results', 'supp_table_demographics');
if ~exist(outDir, 'dir'), mkdir(outDir); end

DATA_ROOT    = 'F:\IC-PAM\OGER_Analyse\Data';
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
% Multi-row header: row 1 = main headers, row 2 = UPDRS sub-headers (unused),
% data starts at row 3.  Columns we need: 1=Code, 4=Age, 5=DOB, 8=Electrode.
demo_file = fullfile(DATA_ROOT, 'ICPAM_EphysData_SDrive', 'ALL_Overview_Of_patients.xlsx');
raw = readcell(demo_file, 'Sheet', 'eligible_intraop');

% First valid data row is the first one with a non-empty Code
isData = false(size(raw,1), 1);
for r = 1:size(raw,1)
    v = raw{r,1};
    isData(r) = ischar(v) || (isstring(v) && strlength(v)>0) || ...
                (iscellstr({v}) && ~isempty(v) && ~strcmp(v,''));
end
% Row 1 might be a section banner; data is whatever has a real Code.
data_rows = find(isData);
% Drop the first row if it's the header word "Code"
if ~isempty(data_rows) && strcmpi(string(raw{data_rows(1),1}), "Code")
    data_rows(1) = [];
end

% Build a small lookup keyed by Code: Age, Electrode (only for rows in eligible_intraop)
elig_codes = string(arrayfun(@(r) string(raw{r,1}), data_rows));
elig_age   = arrayfun(@(r) toscalar(raw{r,4}), data_rows);
elig_elec  = string(arrayfun(@(r) string(raw{r,8}), data_rows));

% Master demo table — one row per intraop cohort patient (n=42), even if
% some are missing from eligible_intraop.  Age / Electrode get NaN /
% "(unknown)" in that case.
T_demo = table( ...
    intraop_patients, ...
    nan(n_intra, 1), ...
    repmat("(unknown)", n_intra, 1), ...
    'VariableNames', {'Code', 'Age', 'Electrode'});
for i = 1:n_intra
    j = find(elig_codes == intraop_patients(i), 1);
    if ~isempty(j)
        T_demo.Age(i)       = elig_age(j);
        T_demo.Electrode(i) = elig_elec(j);
    end
end
missing_from_demo = intraop_patients(strlength(T_demo.Electrode)==0 | T_demo.Electrode == "(unknown)" | isnan(T_demo.Age));
% Strict "missing from eligible_intraop"
missing_from_demo = setdiff(intraop_patients, elig_codes, 'stable');
fprintf('Demo table size (intraop master): %d patients\n', height(T_demo));
if ~isempty(missing_from_demo)
    fprintf('  not in eligible_intraop sheet (Age missing — Sex still recovered from Pats.xlsx):\n');
    for i = 1:numel(missing_from_demo), fprintf('    %s\n', missing_from_demo(i)); end
end

% Canonicalise electrode strings.  The eligible_intraop sheet has many
% spelling variants for the same lead model.
T_demo.Electrode = canon_electrode(T_demo.Electrode);

% Hardcode SenSight for the postop sub-cohort (verified from Lead-DBS
% reco.props.elmodel for all 11 patients — supersedes any "(unknown)" /
% inconsistent eligible_intraop entry).
post_idx_demo = ismember(T_demo.Code, postop_patients);
T_demo.Electrode(post_idx_demo) = "Medtronic SenSight (B33005)";

%% 3. Gender from Pats.xlsx (one row per hemisphere; dedupe by Code)
pats_file = fullfile(repoRoot, 'reference_data', 'Pats.xlsx');
T_pats = readtable(pats_file, 'VariableNamingRule', 'preserve');
T_pats.Code = string(T_pats.Code);
[~, ia] = unique(T_pats.Code, 'stable');
T_pats = T_pats(ia, {'Code', 'FirstName', 'Gender'});

% Backfill heuristic: load optional firstname → gender map (gitignored
% file; format: <firstname>,<m|f> per line; # comments).  Used only when
% Pats.xlsx Gender column is empty for a patient.
firstname_male = strings(0);
firstname_female = strings(0);
fmap_file = fullfile(repoRoot, 'reference_data', 'firstname_to_gender.csv');
if exist(fmap_file, 'file')
    fid = fopen(fmap_file, 'r');
    raw = textscan(fid, '%s %s', 'Delimiter', ',', 'CommentStyle', '#');
    fclose(fid);
    is_male = strcmpi(strtrim(raw{2}), 'm');
    firstname_male   = string(strtrim(raw{1}(is_male)));
    firstname_female = string(strtrim(raw{1}(~is_male)));
end

T_demo.Gender = strings(height(T_demo), 1);
for i = 1:height(T_demo)
    j = find(T_pats.Code == T_demo.Code(i), 1);
    g = "";
    if ~isempty(j)
        g = lower(string(T_pats.Gender(j)));
    end
    if ismember(g, ["m","male"]),       T_demo.Gender(i) = "m";
    elseif ismember(g, ["w","f","female"]), T_demo.Gender(i) = "f";
    else
        % heuristic from FirstName
        fn = "";
        if ~isempty(j), fn = string(T_pats.FirstName(j)); end
        if ismember(fn, firstname_male)
            T_demo.Gender(i) = "m";
        elseif ismember(fn, firstname_female)
            T_demo.Gender(i) = "f";
        else
            T_demo.Gender(i) = "?";
            fprintf('  unknown gender — patient %s, FirstName "%s"\n', T_demo.Code(i), fn);
        end
    end
end

%% 4. Postop thresholds (motor: Kapsel-type only;  EMG: all contacts)
% Bin-midpoint convention: subtract 0.05 from the CRF-recorded threshold
% to match the analysis pipeline's overview.ClinAny.
hems = categorical({'right','left'});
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
        % EMG threshold (always motor by construction; no Type filter)
        e = cd_.mA_thresh_EMG_HFSany(r);
        if isfinite(e), postop_emg_thresh(end+1) = e - 0.05; end %#ok<SAGROW>
    end
end

%% 5. Per-cohort sub-tables
intra_idx = ismember(T_demo.Code, intraop_patients);
post_idx  = ismember(T_demo.Code, postop_patients);
T_intra = T_demo(intra_idx, :);
T_post  = T_demo(post_idx,  :);

% Restrict to the analysis set: stimulation sites with a recorded clinical
% threshold (the n=352 reported in Suppl. Fig. 1 / Table 1).  Bin-midpoint
% convention (PatTable raw value − 0.25) matches overview.ClinAny in the
% analysis pipeline.  Censored (Inf) entries in the EMG threshold are
% then dropped.
P_kept = P(~isnan(P.clin_any), :);

intra_motor_thresh = P_kept.clin_any - 0.25;
intra_emg_thresh   = P_kept.emg_any(isfinite(P_kept.emg_any)) - 0.25;

intra_hemis = numel(unique(strcat(string(P_kept.Patient), string(P_kept.Hemisphere)), 'stable'));
intra_traj  = height(P_kept);
% Note: intra_hemis here is 80 (one more than the n=79 reported in
% Suppl. Fig. 1).  The trial profile's 79 reflects an additional
% per-hemisphere EMG-coverage criterion not captured in PatTable; the
% n=352 stimulation sites match exactly.

post_hemis    = 2 * n_post;          % every postop patient was tested bilaterally
post_contacts = 16 * n_post;         % 8 contacts × 2 sides per patient

%% 6. Build output table
T_out = cell2table( ...
    [{'n', n_intra, n_post}; ...
     {'Age (years), mean ± SD', fmt_msd(T_intra.Age), fmt_msd(T_post.Age)}; ...
     {'Sex (m/f)', sex_str(T_intra.Gender), sex_str(T_post.Gender)}; ...
     {'Hemispheres tested (n)', intra_hemis, post_hemis}; ...
     {'Stimulation sites / contacts (n)', intra_traj, post_contacts}; ...
     {'Electrode type', uniq_join(T_intra.Electrode), uniq_join(T_post.Electrode)}; ...
     {'Motor threshold, clinical (mA), mean ± SD', fmt_msd(intra_motor_thresh), fmt_msd(postop_motor_thresh)}; ...
     {'Motor threshold, EMG (mA), mean ± SD',      fmt_msd(intra_emg_thresh),   fmt_msd(postop_emg_thresh)}], ...
    'VariableNames', {'Item', 'Intraop_cohort', 'Postop_subcohort'});

fprintf('\n');
disp(T_out);

xlsxPath = fullfile(outDir, 'supp_table_demographics.xlsx');
if exist(xlsxPath,'file'), delete(xlsxPath); end
writetable(T_out, xlsxPath);
fprintf('\nWrote %s\n', xlsxPath);

n_age_intra = sum(~isnan(T_intra.Age));
fprintf('\nFootnotes:\n');
fprintf(' - The postoperative sub-cohort is a subset of the intraoperative cohort.\n');
if n_age_intra < n_intra
    fprintf(' - Age available for %d/%d intraop patients (2 patients missing\n', n_age_intra, n_intra);
    fprintf('   from the source file: %s).\n', strjoin(missing_from_demo, ', '));
end


%% ── helpers ───────────────────────────────────────────────────────────────
function s = fmt_msd(x)
x = x(:);
x = x(~isnan(x));
if isempty(x), s = '—'; return; end
s = sprintf('%.1f ± %.1f', mean(x), std(x));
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
% xlsread/readcell can return numeric, char, or {missing}; normalise to double
if isnumeric(x) && isscalar(x), v = double(x);
elseif isempty(x) || (iscell(x) && isempty(x{1})), v = NaN;
elseif ismissing(x), v = NaN;
elseif ischar(x) || isstring(x), v = str2double(x);
else, v = NaN;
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
        out(i) = in(i);   % keep as-is if no rule matches
    end
end
end
