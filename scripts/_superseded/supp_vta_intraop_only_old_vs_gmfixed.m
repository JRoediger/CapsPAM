% supp_vta_intraop_only_old_vs_gmfixed.m
%
% Direct comparison: same-condition (train=1/test=1) intraop-only VTA model,
% OLD (EFields_OSS, uncorrected -- raw Tip coordinate as both the matching
% key AND the simulated electrode position) vs NEW (GM_fixed, corrected --
% simulated electrode TipPosition shifted 0.5mm proximal per
% JR_intraop_VTAs_pipeline.py's get_unit_directions(), exact Label+Depth
% file match). This is the E-field/VTA-based analogue of
% supp_distance_intraop_only.m vs supp_distance_intraop_only_tipcorrected.m
% -- same question (does the tip-to-contact-center correction change
% results?), asked of the actual biophysical field simulation instead of a
% pure Euclidean-distance proxy.
%
% OLD model reuses supp_wpa_vta_features.mat's cached wPAMpct (no
% recomputation -- that cache's per-fiber field extraction already done,
% only the model's train/test setting changes here) -- loadpamdata.m's row
% construction does not depend on settings.train (grepped: no reference),
% so d_intra/ov_intra reloaded with train=1 have the SAME row order as the
% ov table wPAMpct was built against.
%
% NEW model uses supp_vta_gmfixed_features.mat (built by
% supp_vta_gmfixed_features.m), intraop-only by construction (that cache
% has no postop data).

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
amps = 0.5:0.5:7;

settingsBase.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settingsBase.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settingsBase.pamdata.CC        = 4;
settingsBase.pamdata.Diam_load = 2:10;
settingsBase.pamdata.Diam_run  = 2:10;
settingsBase.pamdata.interp    = 'linear';
settingsBase.threshintp    = true;
settingsBase.threshcorrect = true;
settingsBase.applypca = true;
settingsBase.ncomp    = 4;
settingsBase.SEtype = {"Kapsel", "(Kapsel)"};
settingsBase.truncate = false;
settingsBase.useemg = false;
settingsBase.n.intra = 5054;
settingsBase.n.post  = 2576;
settingsBase.train = 1;
settingsBase.randomEffects = 'cond|hemID';   % primary model; definemdlfm degrades this to (1|hemID)
% on single-cohort runs, where cond has no within-cluster contrast.
settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

s_intra1 = definemdlfm(setfield(settingsBase, 'test', 1)); %#ok<SFLD>
fprintf('Formula: %s\n', s_intra1.fm);

%% 1. OLD model (uncorrected, EFields_OSS cache) -- reuse cached wPAMpct
% oldS.ov is loadpamdata's FULL combined (postop+intraop) table, same as
% ov_intra1 here -- loadpamdata's row construction does not depend on
% settings.train/test (grepped: no reference), so the two calls return
% row-identical tables; verified below rather than assumed.
oldS = load(fullfile(repoRoot, 'supp_wpa_vta_features.mat'), 'ov', 'wPAMpct');
[d_intra1, ~, ov_intra1] = loadpamdata(s_intra1);
assert(height(ov_intra1) == height(oldS.ov) && all(string(ov_intra1.Code) == string(oldS.ov.Code)) ...
    && all(ov_intra1.cond == oldS.ov.cond), 'row order mismatch between cached ov and freshly-loaded ov_intra1');
nTraj = height(ov_intra1);

wPAM_flat_old = nan(height(d_intra1), 10);
for i = 1:nTraj
    rows = (i-1)*14 + (1:14);
    wPAM_flat_old(rows, :) = squeeze(oldS.wPAMpct(i,:,:))';
end

fprintf('\n=== OLD (uncorrected tip) VTA model, train=1/test=1, intraop-only ===\n');
[d_old, ov_old, glme_old, pca_old] = run_looAnalysis(d_intra1, ov_intra1, s_intra1, wPAM_flat_old); %#ok<ASGLU>
[stats_old, ~, ov_old] = mdl_stats(d_old, ov_old, s_intra1);
fprintf('AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', stats_old.AUC, stats_old.R2*100, stats_old.MAE, stats_old.n);

%% 2. NEW model (GM_fixed, corrected)
% GM_fixed cache is intraop-only (352 trajectories); place its features at
% exactly the cond==0 positions within the full 528-trajectory ov_intra1
% ordering, matched by (Code,Side,Label,Depth) -- ov_intra1 drops Depth
% (loadpamdata renames Label->Contact and does not keep it), so recover it
% the same way supp_wpa_vta_model.m does, from the last-loaded diameter
% file, and verify row-order correspondence before joining (same
% depthByRow check as that script) rather than assuming it.
newS = load(fullfile(repoRoot, 'supp_vta_gmfixed_features.mat'), 'ovIntra', 'wPAMpct');
ovG = newS.ovIntra;
ovG.Side = string(ovG.Side); ovG.Side(ovG.Side=="re")="right"; ovG.Side(ovG.Side=="li")="left";
keyG = strcat(string(ovG.Code), "_", ovG.Side, "_", string(ovG.Label), "_", string(ovG.Depth));

intraIdx = find(ov_intra1.cond == 0);   % positions of intraop rows within the 528-row table
ov0 = ov_intra1(intraIdx, :);

sRaw10 = load(fullfile(settingsBase.pth_pamdata, 'IntraOP_PA_CC4_comb_10.mat'));
Traw = sRaw10.PatientsIntraOP_PA(:, {'Code','Side','Label','Depth'});
sT = load('PatTable_intraop.mat'); PatTable = sT.PatTable;
threshmat = repmat(PatTable.clin_any, 1, 14)';
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';
binmat    = double(threshmat <= refmat); binmat(isnan(threshmat)) = nan;
ClinAnyRaw = binmat(:);
Traw(isnan(ClinAnyRaw), :) = [];
TrawOv = Traw(1:14:end, :);
TrawOv.Side = string(TrawOv.Side); TrawOv.Side(TrawOv.Side=="re")="right"; TrawOv.Side(TrawOv.Side=="li")="left";
assert(height(TrawOv) == height(ov0), 'TrawOv/ov0 row count mismatch');

if all(string(TrawOv.Code) == string(ov0.Code)) && all(string(TrawOv.Label) == string(ov0.Contact))
    fprintf('  Row-order match OK -- using positional join for Depth.\n');
    keyTraw = strcat(string(TrawOv.Code), "_", TrawOv.Side, "_", string(TrawOv.Label), "_", string(TrawOv.Depth));
else
    error('Row-order mismatch between TrawOv and ov0 -- positional Depth recovery unsafe, needs a key-based fallback (see supp_wpa_vta_model.m).');
end

[tf, loc] = ismember(keyTraw, keyG);
fprintf('GM_fixed feature match to loadpamdata intraop row order: %d / %d\n', sum(tf), numel(tf));

wPAMpct_new = nan(nTraj, 10, 14);
wPAMpct_new(intraIdx(tf), :, :) = newS.wPAMpct(loc(tf), :, :);
wPAM_flat_new = nan(height(d_intra1), 10);
for i = 1:nTraj
    rows = (i-1)*14 + (1:14);
    wPAM_flat_new(rows, :) = squeeze(wPAMpct_new(i,:,:))';
end

fprintf('\n=== NEW (GM_fixed, tip-corrected) VTA model, train=1/test=1, intraop-only ===\n');
[d_new, ov_new, glme_new, pca_new] = run_looAnalysis(d_intra1, ov_intra1, s_intra1, wPAM_flat_new); %#ok<ASGLU>
[stats_new, ~, ov_new] = mdl_stats(d_new, ov_new, s_intra1);
fprintf('AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', stats_new.AUC, stats_new.R2*100, stats_new.MAE, stats_new.n);

fprintf('\n=== Summary ===\n');
fprintf('OLD (uncorrected): AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', stats_old.AUC, stats_old.R2*100, stats_old.MAE, stats_old.n);
fprintf('NEW (GM_fixed)   : AUC=%.3f COD=%.1f%% MAE=%.2f mA n=%d\n', stats_new.AUC, stats_new.R2*100, stats_new.MAE, stats_new.n);

save(fullfile(repoRoot, 'supp_vta_intraop_only_old_vs_gmfixed_results.mat'), 'stats_old', 'stats_new', 'ov_old', 'ov_new');
fprintf('\nSaved supp_vta_intraop_only_old_vs_gmfixed_results.mat\n');
