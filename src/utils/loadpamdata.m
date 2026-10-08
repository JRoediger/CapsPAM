function [data, allpams, overview] = loadpamdata(settings)
% loadpamdata  Load intraop + postop PAM data and clinical thresholds.
%
%   Reads pre-computed PAM .mat files for each axon diameter, merges with
%   clinical side-effect thresholds, and builds the flat data table and
%   per-trajectory overview table used by run_looAnalysis.
%
%   ── Data layout ────────────────────────────────────────────────────────
%   OSS-DBS simulates axon activation at discrete amplitude steps 0.5–7.0 mA
%   (14 steps of 0.5 mA).  Every patient×hemisphere×DBS-contact combination
%   ("trajectory") therefore contributes exactly 14 rows to the flat table.
%   Row order within each block of 14: Amplitude = 0.5, 1.0, ..., 7.0 mA.
%
%   ── ClinAny encoding ──────────────────────────────────────────────────
%   ClinAny is the binary outcome for the GLME.  It equals 1 when a Kapsel-
%   type side effect was observed at or below this amplitude, 0 otherwise.
%   Concretely: ClinAny(k) = (Amplitude(k) >= measured_threshold).
%   ClinDouble is the continuous threshold [mA] stored in every row of the
%   same trajectory (scalar replicated 14×).
%
%   ── Intraop vs. postop sources ────────────────────────────────────────
%   Intraop thresholds come from PatTable_intraop.mat (clin_any column),
%   a pre-processed table built from intraoperative recordings.
%   Postop thresholds come from patient-specific CRF Excel files loaded by
%   addclindata_post (see that function for sheet/column conventions).
%
%   Inputs
%     settings - configuration struct; key fields:
%                  .pth_pamdata   folder with PAM .mat files
%                  .pamdata.CC    contact configuration integer (4 = CC4)
%                  .pamdata.Diam_load  diameter grid [µm] present in files
%                  .mdl.predictor {Amplitude, CSTd_1, …, CSTd_10}
%                  .npred         length(mdl.predictor)
%                  .n.intra / .n.post   expected row counts (preallocates)
%
%   Outputs
%     data     - flat table: 14 amplitude rows × n_trajectories
%                  columns: Code, Side, Contact, cond, Amplitude,
%                           ClinAny, ClinDouble, threshind, intraopthresh, …
%     allpams  - (n_rows × npred-1 × ndiamload) PAM array
%                  third dim = diameter; Amplitude column removed (not a PAM)
%     overview - one row per trajectory with ClinAny (threshold), ChosenTraj,
%                intraopthresh (used as baseline predictor in LOOCV)

ndiamload     = length(settings.pamdata.Diam_load);
allpams_intra = nan(settings.n.intra, settings.npred, ndiamload);
allpams_post  = nan(settings.n.post,  settings.npred, ndiamload);

% Load PAM tables for each simulated axon diameter.
% Files are named IntraOP_PA_CC4_comb_<diam>.mat / PostOP_PA_CC4_comb_<diam>.mat.
% Each file contains a table with one row per amplitude step per trajectory,
% columns Amplitude, CSTd_1 … CSTd_10, plus metadata (Code, Side, Contact…).
%
% settings.pamdata.variant (optional) replaces the '_comb_' infix, selecting an
% alternative PAM dataset with the same table schema -- e.g. '_GM_homogeneous_'
% for the homogeneous-tissue (Cole-Cole-4 grey-matter conductivity) regeneration.
% Omitted/empty reproduces the published '_comb_' dataset exactly.
% settings.pamdata.variantPost (optional) overrides the infix for the POSTOP
% file only -- needed for datasets delivered for one cohort alone (e.g. the
% SynthSeg postop regeneration, which has no intraop counterpart). Harmless
% when the intraop table is excluded from training anyway (settings.train=0).
if isfield(settings, 'pamdata') && isfield(settings.pamdata, 'variant') ...
        && ~isempty(settings.pamdata.variant)
    variantTag = settings.pamdata.variant;
else
    variantTag = '_comb_';
end
if isfield(settings, 'pamdata') && isfield(settings.pamdata, 'variantPost') ...
        && ~isempty(settings.pamdata.variantPost)
    variantTagPost = settings.pamdata.variantPost;
else
    variantTagPost = variantTag;
end
for id = 1:ndiamload
    diam   = settings.pamdata.Diam_load(id);
    suffix = ['_CC', num2str(settings.pamdata.CC), variantTag, num2str(diam), '.mat'];

    s = load(fullfile(settings.pth_pamdata, ['IntraOP_PA', suffix]));
    PatientsIntraOP_PA = s.PatientsIntraOP_PA;
    for ip = 1:settings.npred
        allpams_intra(:, ip, id) = PatientsIntraOP_PA.(settings.mdl.predictor{ip});
    end

    suffixPost = ['_CC', num2str(settings.pamdata.CC), variantTagPost, num2str(diam), '.mat'];
    s = load(fullfile(settings.pth_pamdata, ['PostOP_PA', suffixPost]));
    PatientsPostOP_PA = s.PatientsPostOP_PA;
    for ip = 1:settings.npred
        allpams_post(:, ip, id) = PatientsPostOP_PA.(settings.mdl.predictor{ip});
    end
end

%% Intraop data — clinical thresholds from PatTable_intraop
allpams = [];
data    = table();

% Rename 'Depth' → 'Contact' to match postop naming convention.
PatientsIntraOP_PA.Properties.VariableNames(3) = "Contact";
PatientsIntraOP_PA = removevars(PatientsIntraOP_PA, 'Depth');
PatientsIntraOP_PA.cond(:) = 0;   % 0 = intraoperative recording

% PatTable.clin_any: one threshold per trajectory (scalar, in mA).
% PatTable.emg_any: the same trajectories but derived from intraoperative EMG
%   recordings (amplitude at which the HFS response first exceeds baseline).
% We replicate the chosen column across 14 rows and compare to the Amplitude
% grid to produce ClinAny per row: ClinAny(k) = 1 iff Amplitude(k) >= threshold.
s = load('PatTable_intraop.mat');
PatTable  = s.PatTable;
if isfield(settings, 'useemg') && settings.useemg
    threshmat = repmat(PatTable.emg_any, 1, 14)';
else
    threshmat = repmat(PatTable.clin_any, 1, 14)';
end
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';  % amplitude grid
binmat    = double(threshmat <= refmat);
binmat(isnan(threshmat)) = nan;
PatientsIntraOP_PA.ClinAny = binmat(:);

% ClinDouble: for each trajectory, find the first amplitude step where
% ClinAny flips from 0 to 1 and store its midpoint as a continuous threshold.
% Trajectories with no crossing get NaN (never reached threshold in range).
ytmp       = reshape(PatientsIntraOP_PA.ClinAny, 14, []);
ytmpdiff   = diff(cat(1, ytmp, zeros(1, size(ytmp, 2))));
[ampind, trajind] = find(ytmpdiff == 1);
threshamp         = ampind * 0.5 + 0.25;   % midpoint of the crossing bin
allthreshtmp      = nan(1, size(ytmp, 2));
allthreshtmp(trajind) = threshamp;
allthreshtmp      = repmat(allthreshtmp, 14, 1);
PatientsIntraOP_PA.ClinDouble = allthreshtmp(:);

data    = [data;    PatientsIntraOP_PA];
allpams = [allpams; allpams_intra];

% Remove rows with no clinical label (trajectories outside the amplitude range
% or for which the clinical test was not performed).
indnan = isnan(data.ClinAny);
data(indnan, :)       = [];
allpams(indnan, :, :) = [];

%% Postop data — clinical thresholds from CRF Excel files
% addclindata_post reads each patient's CRF Excel, filters for Kapsel-type
% side effects, and populates ClinAny + ClinDouble columns (see that function).
PatientsPostOP_PA.cond(:)    = 1;   % 1 = postoperative recording
PatientsPostOP_PA.Contact    = categorical(PatientsPostOP_PA.Contact);
data.Type_lim(:)    = "";
data.Type_nonlim(:) = "";
PatientsPostOP_PA = addclindata_post(PatientsPostOP_PA, settings);

data    = [data;    PatientsPostOP_PA];
allpams = [allpams; allpams_post];

% ClinDouble == 0 encodes a missing threshold (no SE in range); treat as NaN.
data.ClinDouble(data.ClinDouble == 0) = nan;

% Harmonise side labels to full strings for consistent categorical matching.
data.Side(data.Side == 're') = 'right';
data.Side(data.Side == 'li') = 'left';

% hemID combines patient code + hemisphere into a single unique electrode ID
% (used in mdl_stats for per-electrode breakdown).
data.hemID = categorical(strcat(string(data.Code), string(data.Side)));

% Apply postop cohort filter file if present (see reference_data/).
filt = {};
filt_file = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
                     'reference_data', 'postop_cohort_filter.txt');
if exist(filt_file, 'file')
    lines = strtrim(readlines(filt_file));
    filt  = cellstr(lines(strlength(lines) > 0 & ~startsWith(lines, '#')));
end
exind = false(height(data), 1);
for k = 1:length(filt)
    exind(data.Code == categorical(filt(k)) & data.cond == 1) = true;
end
data(exind, :)        = [];
allpams(exind, :, :)  = [];

%% Optional: discrete-time hazard reframing (sensitivity analysis)
% settings.truncate = true replaces the default suprathreshold coding
% (every step at/above threshold marked positive) with the more
% conservative "actually observed responses only" coding: the true
% crossing amplitude stays positive, everything above it becomes NaN
% (censored/untested), matching the mA_max non-responder mechanism
% already used above. See truncate_suprathreshold.m. Default (unset or
% false) reproduces the paper's primary analysis unchanged.
if isfield(settings, 'truncate') && settings.truncate
    data.ClinAny = truncate_suprathreshold(data.ClinAny);
end

%% Threshold crossing index (row-level flag for each amplitude step)
% threshind marks the two rows immediately surrounding the threshold:
%   +1 at the row just above threshold (ClinAny first becomes 1)
%   +2 at the row just below threshold (last ClinAny == 0)
% Used by getinterpresults for sub-bin threshold interpolation.
reshapedData   = reshape(data.ClinAny, 14, []);
rowDifferences = diff(reshapedData);
zeroPadding    = zeros(1, size(reshapedData, 2));
threshind      = [rowDifferences; zeroPadding] + [zeroPadding; rowDifferences * 2];
data.threshind = threshind(:);

%% Build overview table (one row per trajectory)
% overview aggregates the per-trajectory summary quantities used by
% mdl_stats, topBottomAccuracy_new, and backproject_glme_cond.
% ClinAny in overview = the continuous threshold ClinDouble from the flat table
% (not the binary ClinAny — the variable name is reused to keep downstream
% code uniform; mdl_stats treats it as a continuous target for R²/MAE).
overview = table();
overview.Code        = data.Code(1:14:end);
overview.Side        = data.Side(1:14:end);
overview.Contact     = data.Contact(1:14:end);
overview.cond        = data.cond(1:14:end);
overview.ClinAny     = data.ClinDouble(1:14:end);   % continuous threshold [mA]
overview.hemID       = data.hemID(1:14:end);
overview.Type_lim    = data.Type_lim(1:14:end);
overview.Type_nonlim = data.Type_nonlim(1:14:end);

%% Match chosen DBS trajectory from PatOverview
% PatOverview_final records which electrode trajectory was clinically selected
% for each patient×hemisphere.  ChosenTraj is the contact label of that
% trajectory and is used to look up the matching intraop threshold for each
% postop contact.
s = load('PatOverview_final.mat');
PatOverview = s.PatOverview;
PatOverview.Hemisphere(strcmp(PatOverview.Hemisphere, 'li')) = 'left';
PatOverview.Hemisphere(strcmp(PatOverview.Hemisphere, 're')) = 'right';
PatOverview.Hemisphere       = categorical(PatOverview.Hemisphere);
PatOverview.Code             = categorical(PatOverview.Code);
PatOverview.Decision_Traject = categorical(PatOverview.Decision_Traject);

for i = 1:height(overview)
    ind = PatOverview.Code == overview.Code(i) & PatOverview.Hemisphere == overview.Side(i);
    if sum(ind) == 1
        overview.ChosenTraj(i) = PatOverview.Decision_Traject(ind);
    else
        error('loadpamdata: patient %s %s not uniquely found in PatOverview_final (%d matches).', ...
              string(overview.Code(i)), string(overview.Side(i)), sum(ind));
    end
end

%% Intraop threshold per postop trajectory (baseline predictor)
% intraopthresh is the intraoperative SE threshold on the same trajectory
% (ChosenTraj contact, same patient, same hemisphere).  It serves as the
% "best available baseline" for predicting postoperative thresholds: a linear
% regression of intraop → postop thresholds is one of the two baseline models
% compared against in run_looAnalysis (see overview.introppred).
% For intraop trajectories (cond==0) intraopthresh is left as NaN.
overview.intraopthresh = nan(height(overview), 1);
for i = 1:height(overview)
    if overview.cond(i) == 1
        ind = overview.ChosenTraj(i) == overview.Contact & ...
              overview.Code(i)       == overview.Code    & ...
              overview.cond          == 0                & ...
              overview.Side(i)       == overview.Side;
        overview.intraopthresh(i) = nanmean(overview.ClinAny(ind));
    end
end
% Manual per-(patient,side) intraop threshold overrides.  Some intraop
% sessions were not recorded under the chosen trajectory label in the
% database; the correct threshold was verified from the patient's CRF.
% Overrides are loaded from reference_data/manual_threshold_overrides.csv
% (gitignored — provided alongside the cohort data via the DTA process).
% File format (no header):
%   <patient_pseudo_id>,<side>,<intraop_thresh_mA>
% Lines starting with '#' are ignored.  Falls back silently if absent.
overrides_file = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
                          'reference_data', 'manual_threshold_overrides.csv');
if exist(overrides_file, 'file')
    fid = fopen(overrides_file, 'r');
    raw = textscan(fid, '%s %s %f', 'Delimiter', ',', 'CommentStyle', '#');
    fclose(fid);
    for k = 1:numel(raw{1})
        sel = overview.Code == string(raw{1}{k}) & ...
              overview.Side == string(raw{2}{k});
        overview.intraopthresh(sel) = raw{3}(k);
    end
end

% Propagate intraopthresh down to all 14 rows of the flat table.
tmp = repmat(overview.intraopthresh', [14, 1]);
data.intraopthresh = tmp(:);

%% Remove Amplitude column from allpams
% allpams is passed to interpPAMdata then ApplyDiamWeightPAM, which expect
% only the 10 CSTd PAM columns.  Amplitude is already in data and is not a
% PAM feature, so it is stripped here.
amppredind          = strcmp(settings.mdl.predictor, 'Amplitude');
allpams(:, amppredind, :) = [];
end
