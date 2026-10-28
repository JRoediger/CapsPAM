% distance_tip_correction_features.m
%
% Rebuilds the distance-to-PLIC feature checkpoint with the INTRAOP contact
% centroid corrected for contact length. The intraop microelectrode has a
% 1mm exposed stimulating/recording contact at its tip; Intraop_Data.xlsx's
% TipX/Y/Z is the physical distal tip of that contact, not its center. The
% correct measurement point is 0.5mm proximal (back toward Tail) along the
% electrode's own trajectory axis at that row:
%
%   dirVec   = Tip - Tail                (points distally, tail->tip)
%   centroid = Tip - 0.5 * dirVec/norm(dirVec)
%
% Tail is a fixed per-trajectory reference point (same for every Depth row
% of a given Code/Hemisphere/Label), so dirVec/norm(dirVec) is the true
% local trajectory unit vector at each row, not an approximation.
%
% Postop is UNCHANGED: reco.scrf.coords_mm already gives Lead-DBS's own
% contact-center coordinates for each of the 8 standard DBS-lead contacts
% (known contact geometry baked into Lead-DBS's reconstruction), not a tip
% marker -- there is no tip/tail correction to apply there.
%
% Reuses the same cached warped PLIC segments as every prior distance
% script (warp_all_plic_segments_to_native[_classic].m) -- no re-warping,
% this only changes which point in native space each row measures FROM.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
bids_root = data_paths('bids_root');
lokas_root = data_paths('lokas_root');
plic_dir = data_paths('plic_dir');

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
settingsBase.train = 2;
settingsBase.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 1. Postop distances -- IDENTICAL to prior scripts, no correction applied
s_post = definemdlfm(setfield(settingsBase, 'test', 0)); %#ok<SFLD>
[data, ~, overview] = loadpamdata(s_post);

distSegCols = arrayfun(@(k) sprintf('dist_%d', k), 1:10, 'UniformOutput', false);
overview.distWhole = nan(height(overview), 1);
for k = 1:10, overview.(distSegCols{k}) = nan(height(overview), 1); end

postPats = unique(overview.Code(overview.cond == 1), 'stable');
for i = 1:numel(postPats)
    p = postPats(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof), continue; end
    r = load(recof); reco = r.reco;
    rows_p = find(overview.Code == p & overview.cond == 1);
    for sideTag = ["right", "left"]
        rows_side = rows_p(string(overview.Side(rows_p)) == sideTag);
        if isempty(rows_side), continue; end
        side = 1; if sideTag == "left", side = 2; end
        if isempty(reco.scrf.coords_mm{side}) || size(reco.scrf.coords_mm{side}, 1) < 8, continue; end
        segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        wholePts = cat(1, segs_native{:});
        for row = rows_side'
            contactnum = str2double(string(overview.Contact(row)));
            if isnan(contactnum) || contactnum < 1 || contactnum > 8, continue; end
            centroid = reco.scrf.coords_mm{side}(contactnum, :);
            overview.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                overview.(distSegCols{k})(row) = min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
end
fprintf('Postop: n trajectories with valid distance: %d / %d\n', ...
    sum(~isnan(overview.distWhole) & overview.cond == 1), sum(overview.cond == 1));

%% 2. Intraop raw loader (unchanged)
diamProbe = 2;
sRaw = load(fullfile(settingsBase.pth_pamdata, sprintf('IntraOP_PA_CC4_comb_%d.mat', diamProbe)));
IntraRaw = sRaw.PatientsIntraOP_PA(:, {'Code','Side','Label','Depth','Amplitude'});
IntraRaw.cond(:) = 0;
sT = load('PatTable_intraop.mat'); PatTable = sT.PatTable;
threshmat = repmat(PatTable.clin_any, 1, 14)';
refmat    = repmat(0.5:0.5:7, size(threshmat, 2), 1)';
binmat    = double(threshmat <= refmat); binmat(isnan(threshmat)) = nan;
IntraRaw.ClinAny = binmat(:);
ytmp = reshape(IntraRaw.ClinAny, 14, []);
ytmpdiff = diff(cat(1, ytmp, zeros(1, size(ytmp, 2))));
[ampind, trajind] = find(ytmpdiff == 1);
threshamp = ampind * 0.5 + 0.25;
allthreshtmp = nan(1, size(ytmp, 2)); allthreshtmp(trajind) = threshamp;
allthreshtmp = repmat(allthreshtmp, 14, 1);
IntraRaw.ClinDouble = allthreshtmp(:);
indnan = isnan(IntraRaw.ClinAny);
IntraRaw(indnan, :) = [];

IntraRaw.Code  = string(IntraRaw.Code);
IntraRaw.Label = string(IntraRaw.Label);
ovIntra = IntraRaw(1:14:end, {'Code','Side','Label','Depth','cond'});
ovIntra.ClinDouble = IntraRaw.ClinDouble(1:14:end);

%% 3. Join Excel Tip+Tail, compute CORRECTED contact-center distances
xlTbl = readtable(data_paths('intraop_xlsx'));
xlTbl.Code = string(xlTbl.Code); xlTbl.Hemisphere = string(xlTbl.Hemisphere); xlTbl.Label = string(xlTbl.Label);

ovIntra.distWhole = nan(height(ovIntra), 1);
for k = 1:10, ovIntra.(distSegCols{k}) = nan(height(ovIntra), 1); end

CONTACT_HALF_LEN = 0.5;  % mm, half of the 1mm exposed tip contact
nCorrected = 0; nDegenerate = 0;

intraPats = unique(ovIntra.Code, 'stable');
for i = 1:numel(intraPats)
    p = intraPats(i);
    for sideTag2 = ["li", "re"]
        rows_side = find(ovIntra.Code == p & ovIntra.Side == sideTag2);
        if isempty(rows_side), continue; end
        sideTag = "left"; if sideTag2 == "re", sideTag = "right"; end
        bidsRecoFile = fullfile(bids_root, "sub-"+string(p), "reconstruction", "sub-"+string(p)+"_desc-reconstruction.mat");
        lokasPath    = fullfile(lokas_root, string(p));
        useBids = isfile(bidsRecoFile);
        useClassic = ~useBids && isfile(fullfile(lokasPath, 'ea_reconstruction.mat'));
        if ~useBids && ~useClassic, continue; end
        if useBids
            segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+string(p)), plic_dir, char(sideTag));
        else
            segs_native = warp_all_plic_segments_to_native_classic(lokasPath, plic_dir, char(sideTag));
        end
        wholePts = cat(1, segs_native{:});
        for row = rows_side'
            xlSel = xlTbl.Code == p & xlTbl.Hemisphere == sideTag2 & xlTbl.Label == string(ovIntra.Label(row)) ...
                & abs(xlTbl.Depth - ovIntra.Depth(row)) < 0.01;
            if sum(xlSel) ~= 1, continue; end
            tipPt  = [xlTbl.TipX(xlSel),  xlTbl.TipY(xlSel),  xlTbl.TipZ(xlSel)];
            tailPt = [xlTbl.TailX(xlSel), xlTbl.TailY(xlSel), xlTbl.TailZ(xlSel)];
            dirVec = tipPt - tailPt;
            dirNorm = norm(dirVec);
            if dirNorm < 1e-6
                nDegenerate = nDegenerate + 1;
                centroid = tipPt;   % fallback: no usable trajectory direction, leave uncorrected
            else
                centroid = tipPt - CONTACT_HALF_LEN * (dirVec / dirNorm);
                nCorrected = nCorrected + 1;
            end
            ovIntra.distWhole(row) = min(vecnorm(wholePts(:,1:3) - centroid, 2, 2));
            for k = 1:10
                ovIntra.(distSegCols{k})(row) = min(vecnorm(segs_native{k}(:,1:3) - centroid, 2, 2));
            end
        end
    end
    fprintf('  intraop distances (tip-corrected): %s (%d/%d patients)\n', p, i, numel(intraPats));
end
fprintf('Intraop: n trajectories with valid distance: %d / %d (%d tip-corrected, %d degenerate direction)\n', ...
    sum(~isnan(ovIntra.distWhole)), height(ovIntra), nCorrected, nDegenerate);

%% 4. Combine postop + intraop (mirrors rotation_masked_features.m section 1 tail)
IntraRaw.Side = string(IntraRaw.Side); ovIntra.Side = string(ovIntra.Side);
IntraRaw.Side(IntraRaw.Side == "re") = "right"; IntraRaw.Side(IntraRaw.Side == "li") = "left";
ovIntra.Side(ovIntra.Side == "re")   = "right"; ovIntra.Side(ovIntra.Side == "li")   = "left";
IntraRaw.hemID = categorical(strcat(IntraRaw.Code, IntraRaw.Side));
ovIntra.hemID  = categorical(strcat(ovIntra.Code, ovIntra.Side));
IntraRaw.Code = string(IntraRaw.Code); ovIntra.Code = string(ovIntra.Code);

ovPost   = overview(overview.cond == 1, :);
dataPost = data(data.cond == 1, :);
dataPost.distWhole = repelem(ovPost.distWhole, 14, 1);
for k = 1:10, dataPost.(distSegCols{k}) = repelem(ovPost.(distSegCols{k}), 14, 1); end
dataPost.Code = string(dataPost.Code); dataPost.Side = string(dataPost.Side); dataPost.Contact = string(dataPost.Contact);
ovPost.Code = string(ovPost.Code); ovPost.Side = string(ovPost.Side); ovPost.Contact = string(ovPost.Contact);

IntraRaw.distWhole = repelem(ovIntra.distWhole, 14, 1);
for k = 1:10, IntraRaw.(distSegCols{k}) = repelem(ovIntra.(distSegCols{k}), 14, 1); end
IntraRaw.Contact = string(IntraRaw.Label);
ovIntra.Contact  = string(ovIntra.Label);

commonDataCols = {'Code','Side','Contact','cond','Amplitude','ClinAny','ClinDouble','hemID','distWhole', distSegCols{:}}; %#ok<CCAT>
dataComb = [IntraRaw(:, commonDataCols); dataPost(:, commonDataCols)];
ovIntra.ClinAny = ovIntra.ClinDouble;
commonOvCols = {'Code','Side','Contact','cond','ClinAny','hemID','distWhole', distSegCols{:}}; %#ok<CCAT>
ovComb = [ovIntra(:, commonOvCols); ovPost(:, commonOvCols)];

keepComb = ~isnan(dataComb.distWhole);
for k = 1:10, keepComb = keepComb & ~isnan(dataComb.(distSegCols{k})); end
dataComb = dataComb(keepComb, :);
keepOv = ~isnan(ovComb.distWhole);
for k = 1:10, keepOv = keepOv & ~isnan(ovComb.(distSegCols{k})); end
ovComb = ovComb(keepOv, :);
fprintf('Combined dataset (tip-corrected intraop): %d flat rows, %d trajectories.\n', height(dataComb), height(ovComb));

save(fullfile(ckDir, 'supp_distance_tipcorrected_features.mat'), 'dataComb', 'ovComb', 'distSegCols');
fprintf('Saved supp_distance_tipcorrected_features.mat\n');
