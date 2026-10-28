% dysarthria_frequency.m  —  Dysarthria frequency in the postoperative cohort
%
% Reports the count and percentage of postoperative contacts at which
% stimulation-induced dysarthria was observed (referenced in Section 2.6
% and the Dysarthria-extended sensitivity row of Suppl. Table 3).
%
% Data source: same as the Dysarthria-extended row in
% supptable3_sensitivity.xlsx — the postop cohort enumerated by
% get_postop_cohort_patients(), reading dysarthria flags from each
% patient's CRF_<pat>.xlsx via TMSiAnalysis_loadclindata.
%
% CRF encoding (confirmed by inspection):
%   Type             - dose-limiting SE type (string), e.g. "Kapsel",
%                      "(Kapsel)", "Dysarthrie", "Unwohlsein", …
%   Type_nonLimiting - one other SE type observed at higher amplitude
%                      (single string; empty if none)
%   mA_thresh_clinany - threshold of the limiting SE (mA)
%
% Motor contraction is defined by Type ∈ {Kapsel, (Kapsel)}.
% Dysarthria is the string "Dysarthrie".
%
% When dysarthria is the dose-limiting type (Type == "Dysarthrie"), it was
% observed at a lower amplitude than any other SE — in particular, at a
% lower amplitude than motor contraction when motor is also present.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));

outDir = fullfile(repoRoot, 'results', 'sensitivity_dysarthria');
if ~exist(outDir, 'dir'), mkdir(outDir); end

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');

%% 1. Determine postop cohort (same list as loadpamdata.m uses)
patients = get_postop_cohort_patients(pth_pamdata);
fprintf('Postop cohort: %d patients\n', numel(patients));

%% 2. Per-contact flags across the cohort
motor_types = ["Kapsel", "(Kapsel)"];
rows = cell(0, 1);
for i = 1:numel(patients)
    p = patients(i);
    try
        cd_ = TMSiAnalysis_loadclindata(char(p), pth_clindata);
    catch ME
        warning('supp_dysarthria: CRF load failed for %s — %s', p, ME.message);
        continue
    end
    for r = 1:height(cd_)
        typeLim   = string(cd_.Type(r));
        typeNL    = string(cd_.Type_nonLimiting(r));
        if strlength(typeNL) == 0, typeNL = ""; end
        mA_lim    = cd_.mA_thresh_clinany(r);
        mA_nl     = cd_.mA_nonLimiting(r);

        has_dysarth_lim = typeLim == "Dysarthrie";
        has_dysarth_nl  = typeNL  == "Dysarthrie";
        has_motor_lim   = ismember(typeLim, motor_types);
        has_motor_nl    = ismember(typeNL,  motor_types);

        has_dysarth = has_dysarth_lim | has_dysarth_nl;
        has_motor   = has_motor_lim   | has_motor_nl;

        rows{end+1, 1} = { ...
            p, string(cd_.Hemisphere(r)), cd_.Contact(r), typeLim, typeNL, ...
            mA_lim, mA_nl, has_dysarth_lim, has_dysarth_nl, has_dysarth, ...
            has_motor_lim, has_motor_nl, has_motor}; %#ok<SAGROW>
    end
end
T = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'patient','hemisphere','contact','Type','Type_nonLimiting', ...
     'mA_thresh_clinany','mA_nonLimiting', ...
     'has_dysarth_lim','has_dysarth_nonlim','has_dysarth', ...
     'has_motor_lim','has_motor_nonlim','has_motor'});

%% 3. Sanity: total should be 176
N = height(T);
fprintf('Total contacts: %d  (paper: 176)\n', N);
if N ~= 176
    error('supp_dysarthria: expected 176 contacts, got %d — halting.', N);
end

%% 4. Core numbers for the manuscript + context
n_dysarth           = sum(T.has_dysarth);
pct_dysarth         = 100 * n_dysarth / N;
n_both              = sum(T.has_motor & T.has_dysarth);
n_only_dysarth      = sum(T.has_dysarth & ~T.has_motor);
% Dose-limiting dysarthria = Type == "Dysarthrie" — dysarthria was the FIRST
% SE observed as amplitude ramped.  Note: the CRF convention is for the
% operator to stop ramping after the first dose-limiting SE, so motor
% contraction is generally NOT observed at these contacts (would have
% required further ramping).  Hence "dysarthria at lower amp than motor"
% in the strict sense (both observed, dysarthria first) ≈ 0; the clinically
% meaningful count is simply "dysarthria was dose-limiting".
n_dysarth_limiting     = sum(T.has_dysarth_lim);
n_dysarth_strict_first = sum(T.has_dysarth_lim & T.has_motor_nonlim);

fprintf('\n==========================================\n');
fprintf('  DYSARTHRIA FREQUENCY — postoperative cohort\n');
fprintf('==========================================\n');
fprintf('  Total contacts tested       : %d\n', N);
fprintf('  Contacts with dysarthria    : %d  (%.1f%%)\n', n_dysarth, pct_dysarth);
fprintf('  Both motor and dysarthria   : %d\n', n_both);
fprintf('  Only dysarthria (no motor)  : %d\n', n_only_dysarth);
fprintf('  Dose-limiting dysarthria    : %d\n', n_dysarth_limiting);
fprintf('    (Type == "Dysarthrie" — dysarthria was the first SE observed)\n');
fprintf('  ... with motor also observed: %d\n', n_dysarth_strict_first);
fprintf('    (strict "dysarthria before motor" — rare, because CRF protocol\n');
fprintf('     stops ramping after the first dose-limiting SE)\n');

fprintf('\n  Reported in Section 2.6:\n');
fprintf('    "dysarthria was reported at %d of %d contacts (%.1f%%)"\n', ...
        n_dysarth, N, pct_dysarth);

%% 5. Output files (xlsx primary + csv for scripting)
summary = table( ...
    N, n_dysarth, round(pct_dysarth, 1), ...
    n_both, n_only_dysarth, n_dysarth_limiting, n_dysarth_strict_first, ...
    'VariableNames', {'n_contacts_total','n_with_dysarthria', ...
        'pct_with_dysarthria','n_both_motor_and_dysarthria', ...
        'n_only_dysarthria_no_motor','n_dysarthria_dose_limiting', ...
        'n_dysarthria_strictly_before_motor'});

xlsxPath = fullfile(outDir, 'sensitivity_dysarthria_frequency.xlsx');
if exist(xlsxPath, 'file'), delete(xlsxPath); end
writetable(summary, xlsxPath);
writetable(summary, fullfile(outDir, 'sensitivity_dysarthria_frequency.csv'));

% Full per-contact table (useful for reviewer queries / auditing)
writetable(T, fullfile(outDir, 'sensitivity_dysarthria_per_contact.xlsx'));

fprintf('\nOutputs written to: %s\n', outDir);
