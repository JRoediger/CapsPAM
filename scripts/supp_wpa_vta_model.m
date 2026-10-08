% supp_wpa_vta_model.m
%
% WP-A rung: VTA-based E-field surrogate for PLIC segment activation,
% substituted in place of the PAM (pathway activation model) CSTd_1..10
% features, keeping the rest of the modeling pipeline (PCA -> 4 components,
% GLME, LOOCV, threshold calibration) identical to run_all.m.
%
% VTA definition: field magnitude (channel 1 of the EFields_OSS
% *_E_field_solution_7.0<label><depth>.nii files -- verified to equal
% sqrt(ch2^2+ch3^2+ch4^2) to within float rounding, i.e. channels 2:4 are
% the Ex/Ey/Ez vector components and channel 1 is their precomputed norm)
% >= 0.2
% V/mm, at the reference 7 mA solve linearly rescaled to each 0.5-7 mA
% amplitude step. A PLIC segment's activation percentage at a given
% amplitude is the percentage of its 100 constituent fibres (from the
% Sahin_CST/CSTd segmentation, warped to native space) that have at least
% one sample point inside the VTA.
%
% ── Trajectory <-> E-field-file matching ─────────────────────────────────
% Coordinate-nearest matching against each file's local-window centre
% (rather than string-matching the filename's direction-letter/depth
% suffix), using the SAME native, brainshift-corrected space the E-fields
% were solved in: reco.scrf.coords_mm (postop contact centroid) / the
% documented intraop tip coordinate (New_coordsaftercheckingraw.xlsx,
% independently validated to match E-field window centres to ~0.35mm).
% reco.scrf is preferred over reco.native/reco.mni; classic Lokas
% reconstructions that lack a saved .scrf block fall back to the BIDS
% backup at G:\ICPAMv3backup\derivatives\leaddbs (same reconstruction
% pipeline, scrf saved there for some patients where Lokas isn't).
%
% MATCH_TOL_MM is deliberately looser than a single-contact spacing
% (~2mm): the old EFields_OSS cache only has fields for the 1-3 contacts
% actually tested per trajectory/lead, not the full postop 8-contact set,
% so nearest-file distance cleanly separates true matches (~1-2mm,
% registration/localization noise) from "no field available, nearest
% neighbour is a different physical contact" (>3mm) -- verified per-contact
% on sample leads before fixing this threshold.
%
% Uses the OLD EFields_OSS cache (patient/hemisphere/depth resolution, not
% the full clinically-tested contact set) to prototype this pipeline ahead
% of the fresh E-field regeneration currently in progress separately.
% Trajectories without a matched field or without a native-space PLIC warp
% are dropped (all 10 segments NaN -> excluded), same as any other
% missing-predictor handling in this pipeline.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
lokas_root = fullfile(DATA_ROOT, 'Imaging', 'Lokas');
bids_root  = 'G:\ICPAMv3backup\derivatives\leaddbs';
plic_dir   = fullfile(DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
efpth      = fullfile(DATA_ROOT, 'EFields_OSS');
REF_MA     = 7.0;
VTA_THRESH = 0.2;
MATCH_TOL_MM = 2.5;

settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca = true;
settings.ncomp    = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false;
settings.useemg = false;
settings.train  = 2;
settings.n.intra = 5054;
settings.n.post  = 2576;
settings.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 1. Index available E-field files: parse filenames, get each file's centre
% world coordinate (cheap header-only read) for coordinate-nearest matching.
d = dir(efpth);
fnames = string({d.name});
fnames = fnames(endsWith(fnames, '.nii'));
pat = "(?<code>.+)_(?<side>left|right)_E_field_solution_7\.0(?<label>[A-Z]+)(?<depth>-?\d+\.?\d*)\.nii";
tok = regexp(fnames, pat, 'names');

nF = numel(fnames);
fCode = strings(nF,1); fSide = strings(nF,1);
fCenter = nan(nF,3);
for i = 1:nF
    if isempty(tok{i}), continue; end
    fCode(i) = tok{i}.code; fSide(i) = tok{i}.side;
    info = niftiinfo(char(fullfile(efpth, fnames(i))));
    aff = info.Transform.T';
    sz = info.ImageSize(1:3);
    c0 = (sz-1)/2;
    w = aff * [c0(:); 1];
    fCenter(i,:) = w(1:3)';
end
fprintf('Indexed %d E-field files.\n', nF);

%% 2. Load clinical/row structure. loadpamdata returns the FULL combined
% table (both cond==0 intraop and cond==1 postop rows) regardless of
% settings.test -- that field is only consumed later inside run_looAnalysis.
% Calling it twice (as run_all.m does) is redundant but harmless; kept for
% parity with run_all.m's settings objects (s_post/s_intra differ in .fm).
s_post = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d_post, ~, ov_post] = loadpamdata(s_post);
s_intra = definemdlfm(setfield(settings, 'test', 1)); %#ok<SFLD>
[d_intra, ~, ov_intra] = loadpamdata(s_intra);

fprintf('Combined table: %d trajectories (%d intraop, %d postop)\n', ...
    height(ov_post), sum(ov_post.cond==0), sum(ov_post.cond==1));

% Recover intraop Depth (dropped by loadpamdata's Contact rename). Use the
% LAST-loaded diameter file (Diam_load(end)=10), matching which
% PatientsIntraOP_PA loadpamdata actually retains post-loop.
sRaw = load(fullfile(settings.pth_pamdata, 'IntraOP_PA_CC4_comb_10.mat'));
Traw = sRaw.PatientsIntraOP_PA(:, {'Code','Side','Label','Depth'});
sT = load('PatTable_intraop.mat'); PatTable = sT.PatTable;
threshmat = repmat(PatTable.clin_any, 1, 14)';
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';
binmat    = double(threshmat <= refmat); binmat(isnan(threshmat)) = nan;
ClinAnyRaw = binmat(:);
Traw(isnan(ClinAnyRaw), :) = [];
TrawOv = Traw(1:14:end, :);

ov0 = ov_post(ov_post.cond == 0, :);   % intraop subset of the combined table
fprintf('Depth-recovery cross-check: TrawOv=%d rows vs intraop subset=%d rows\n', height(TrawOv), height(ov0));
if height(TrawOv) == height(ov0) && all(string(TrawOv.Code) == string(ov0.Code)) && all(string(TrawOv.Label) == string(ov0.Contact))
    fprintf('  Row-order match OK -- using positional join for Depth.\n');
    depthByRow = true;
else
    fprintf('  Row-order mismatch -- falling back to (Code,Side,Label) key join (ambiguous for multi-depth trajectories, first match used).\n');
    depthByRow = false;
end

xlTbl = readtable(fullfile(DATA_ROOT, 'New_coordsaftercheckingraw.xlsx'), 'Sheet', 'Tabelle1');
xlTbl.Code = string(xlTbl.Code); xlTbl.Hemisphere = string(xlTbl.Hemisphere); xlTbl.Label = string(xlTbl.Label);
sidemap = containers.Map({'li','re'}, {'left','right'});

%% 3. Reconstruction lookup (Lokas classic; BIDS fallback for missing/lacking .scrf)
recoCache = containers.Map();

%% 4. Match each trajectory to an E-field file (coordinate-nearest, <MATCH_TOL_MM)
% -- Postop: contact centroid from reco.scrf.coords_mm --
ov_post.matchFile = strings(height(ov_post), 1);
ov_post.matchDist = nan(height(ov_post), 1);
for i = 1:height(ov_post)
    if ov_post.cond(i) ~= 1, continue; end
    code = string(ov_post.Code(i)); side = string(ov_post.Side(i));
    contactnum = str2double(string(ov_post.Contact(i)));
    if isnan(contactnum), continue; end
    if ~isKey(recoCache, code)
        recoCache(code) = get_reco_with_scrf(code, lokas_root, bids_root);
    end
    reco = recoCache(code);
    if isempty(reco) || ~isfield(reco,'scrf') || ~isfield(reco.scrf,'coords_mm'), continue; end
    sideidx = 1; if side == "left", sideidx = 2; end
    if numel(reco.scrf.coords_mm) < sideidx || isempty(reco.scrf.coords_mm{sideidx}) ...
            || size(reco.scrf.coords_mm{sideidx},1) < 8
        continue
    end
    centroid = reco.scrf.coords_mm{sideidx}(contactnum, :);
    m = fCode == code & fSide == side;
    if ~any(m), continue; end
    idxs = find(m);
    dd = vecnorm(fCenter(idxs,:) - centroid, 2, 2);
    [mind, mi] = min(dd);
    ov_post.matchDist(i) = mind;
    if mind < MATCH_TOL_MM
        ov_post.matchFile(i) = fnames(idxs(mi));
    end
end
fprintf('POSTOP matched: %d / %d\n', sum(ov_post.matchFile ~= "" & ov_post.cond==1), sum(ov_post.cond==1));

% -- Intraop: documented tip coordinate from New_coordsaftercheckingraw.xlsx --
ov_intra.matchFile = strings(height(ov_intra), 1);
ov_intra.matchDist = nan(height(ov_intra), 1);
intraRows = find(ov_intra.cond == 0);
for ii = 1:numel(intraRows)
    i = intraRows(ii);
    if depthByRow
        code = string(TrawOv.Code(ii)); sidecode = string(TrawOv.Side(ii));
        label = string(TrawOv.Label(ii)); depth = TrawOv.Depth(ii);
    else
        code = string(ov_intra.Code(i));
        sidecodeFull = string(ov_intra.Side(i));
        sidecode = "li"; if sidecodeFull == "right", sidecode = "re"; end
        label = string(ov_intra.Contact(i));
        keySel = TrawOv.Code == code & TrawOv.Side == sidecode & TrawOv.Label == label;
        if ~any(keySel), continue; end
        f0 = find(keySel, 1); depth = TrawOv.Depth(f0);
    end
    side = sidemap(char(sidecode));
    xlSel = xlTbl.Code == code & xlTbl.Hemisphere == sidecode & xlTbl.Label == label & abs(xlTbl.Depth - depth) < 1e-6;
    if sum(xlSel) ~= 1, continue; end
    tip = [xlTbl.TipX(xlSel), xlTbl.TipY(xlSel), xlTbl.TipZ(xlSel)];
    m = fCode == code & fSide == side;
    if ~any(m), continue; end
    idxs = find(m);
    dd = vecnorm(fCenter(idxs,:) - tip, 2, 2);
    [mind, mi] = min(dd);
    ov_intra.matchDist(i) = mind;
    if mind < MATCH_TOL_MM
        ov_intra.matchFile(i) = fnames(idxs(mi));
    end
end
fprintf('INTRAOP matched: %d / %d\n', sum(ov_intra.matchFile ~= "" & ov_intra.cond==0), sum(ov_intra.cond==0));

save(fullfile(repoRoot, 'supp_wpa_vta_matching.mat'), 'ov_post', 'ov_intra', 'fCode','fSide','fCenter','fnames', '-v7.3');
fprintf('Saved supp_wpa_vta_matching.mat (checkpoint before fibre extraction)\n');

%% 5. Per-trajectory fibre-max field, then per-amplitude VTA segment %.
% ov_post and ov_intra are the SAME combined table (see note above); only
% their matchFile/matchDist columns differ, since postop rows were matched
% only in the ov_post pass and intraop rows only in the ov_intra pass. Take
% the union so both conditions carry their match into one working table.
ov = ov_post;
ov.matchFile(ov.cond == 0) = ov_intra.matchFile(ov.cond == 0);
ov.matchDist(ov.cond == 0) = ov_intra.matchDist(ov.cond == 0);

segCache = containers.Map();   % key: Code_Side -> segs_native {1x10}
amps = 0.5:0.5:7;
nTraj = height(ov);
wPAMpct = nan(nTraj, 10, numel(amps));

t0 = tic;
for i = 1:nTraj
    if ov.matchFile(i) == "", continue; end
    code = string(ov.Code(i)); side = string(ov.Side(i));
    segkey = code + "_" + side;
    if ~isKey(segCache, segkey)
        try
            segs = warp_all_plic_segments_to_native_classic(fullfile(lokas_root, code), plic_dir, char(side));
            segCache(segkey) = segs;
        catch ME
            fprintf('  WARN seg warp failed %s: %s\n', segkey, ME.message);
            segCache(segkey) = [];
        end
    end
    segs = segCache(segkey);
    if isempty(segs), continue; end
    fiber_max = efield_fiber_max(fullfile(efpth, ov.matchFile(i)), segs);
    pct = vta_segment_pct(fiber_max, amps, REF_MA, VTA_THRESH);   % [10 x 14]
    wPAMpct(i,:,:) = pct;
    if mod(i,50) == 0
        fprintf('  ...%d/%d trajectories processed (%.1f min elapsed)\n', i, nTraj, toc(t0)/60);
    end
end
fprintf('Trajectories with usable VTA features: %d / %d (%.1f min)\n', ...
    sum(~isnan(wPAMpct(:,1,1))), nTraj, toc(t0)/60);

save(fullfile(repoRoot, 'supp_wpa_vta_features.mat'), 'ov', 'wPAMpct', 'amps', '-v7.3');
fprintf('Saved supp_wpa_vta_features.mat (checkpoint before modeling)\n');

%% 6. Expand trajectory-level VTA percentages to flat per-amplitude-row wPAM,
% matching d_post/d_intra row order (14 rows/trajectory, Amplitude 0.5:0.5:7).
% d_post and d_intra have the same row structure/order as ov (both built
% from the same loadpamdata call pattern), so index by trajectory position.
wPAM_flat = nan(height(d_post), 10);
for i = 1:nTraj
    rows = (i-1)*14 + (1:14);
    wPAM_flat(rows, :) = squeeze(wPAMpct(i,:,:))';   % 14 x 10
end

%% 7. Keep EXACTLY the same sample as the original PAM-based run (all 361
% intraop + 176 postop trajectories, matching run_all.m/loadpamdata's n.intra
% /n.post) -- do NOT delete unmatched trajectories from the tables. Missing
% VTA features are left as NaN in wPAM_flat and propagate naturally through
% the existing pipeline exactly the way other missingness already does in
% this codebase (e.g. ClinDouble/threshind NaN handling in loadpamdata):
%   - applypcaonpam's pca(...) call defaults to 'Rows','complete', silently
%     excluding NaN rows from the fit while still projecting (and getting
%     NaN back for) every row afterwards.
%   - fitglme excludes rows with a NaN predictor from the fit automatically.
%   - predict() returns NaN for rows with a NaN predictor.
%   - mdl_stats/topBottomAccuracy_new already use nanmean/'Rows','complete'
%     throughout, and the per-electrode reshape(...,3,2) needs the row COUNT
%     per lead to match the original 6 directional contacts -- which it now
%     does, since no rows are removed.
% This makes the VTA and PAM runs directly comparable on the identical
% sample; the coverage gap only shows up as a reduced *effective* N in the
% fitted/reported statistics, not a different literal sample.
fprintf('\nField/VTA-feature coverage (informational, not filtered): %d / %d trajectories (%d intraop, %d postop)\n', ...
    sum(all(~isnan(wPAMpct(:,:,1)), 2)), nTraj, ...
    sum(all(~isnan(wPAMpct(:,:,1)), 2) & ov.cond==0), sum(all(~isnan(wPAMpct(:,:,1)), 2) & ov.cond==1));

%% 8. Re-run the SAME modeling pipeline as run_all.m, VTA features in place of PAM
fprintf('\n=== VTA MODEL: RUN 1: train=both, test=0 (postop) ===\n');
[d_post_f, ov_post_f, glme_post, pcainfo_post] = run_looAnalysis(d_post, ov_post, s_post, wPAM_flat);
[stats_post, ~, ov_post_f] = mdl_stats(d_post_f, ov_post_f, s_post);
res_post = topBottomAccuracy_new(ov_post_f, '1', 1);

fprintf('\n=== VTA MODEL: RUN 2: train=both, test=1 (intraop) ===\n');
[d_intra_f, ov_intra_f, glme_intra, pcainfo_intra] = run_looAnalysis(d_intra, ov_intra, s_intra, wPAM_flat);
[stats_intra, ~, ov_intra_f] = mdl_stats(d_intra_f, ov_intra_f, s_intra);

%% 9. Summary vs. paper's PAM-based numbers
fprintf('\n==========================================\n');
fprintf('  VTA-BASED MODEL (0.2 V/mm) vs PAM-BASED (paper)\n');
fprintf('==========================================\n');
fprintf('\n  test=0 / postop  (train=both, n=%d)\n', height(ov_post_f));
fprintf('  AUC : %.3f   [PAM/paper: 0.97]\n', stats_post.AUC);
fprintf('  COD : %.1f%%  [PAM/paper: 35.3%%]\n', stats_post.R2 * 100);
fprintf('  MAE : %.2f mA [PAM/paper: 0.59]\n', stats_post.MAE);
fprintf('\n  test=1 / intraop (train=both, n=%d)\n', height(ov_intra_f));
fprintf('  AUC : %.3f   [PAM/paper: 0.95]\n', stats_intra.AUC);
fprintf('  COD : %.1f%%  [PAM/paper: 30.9%%]\n', stats_intra.R2 * 100);
fprintf('  MAE : %.2f mA [PAM/paper: 0.84]\n', stats_intra.MAE);
fprintf('\n  Contact-level accuracy (postop) -- see res_post table above [PAM/paper: 50%%, 59%%, 45%%, 84%%]\n');
fprintf('==========================================\n\n');

save(fullfile(repoRoot, 'supp_wpa_vta_results.mat'), 'stats_post', 'stats_intra', 'res_post', ...
    'ov_post_f', 'ov_intra_f', '-v7.3');
fprintf('Saved supp_wpa_vta_results.mat\n');
