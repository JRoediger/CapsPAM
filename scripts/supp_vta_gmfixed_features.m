% supp_vta_gmfixed_features.m
%
% Builds intraop VTA/E-field-based PLIC segment activation features from the
% NEW "GM_fixed" OSS-DBS E-field regeneration (F:\...\Efields\
% EFields_homogeneous_16082026\efields_intraop_GM_fixed), as a real-physics
% counterpart to supp_wpa_vta_model.m's old EFields_OSS-based prototype.
%
% Per efields_intraop_script/JR_intraop_VTAs_pipeline.py, this cache was
% generated with the electrode's simulated TipPosition already shifted 0.5mm
% proximal from the documented Tip coordinate (the SAME tip-to-contact-center
% correction independently derived for the distance model -- see
% supp_distance_tip_correction_features.m). The E-field LATTICE/window
% itself stays centred on the raw (undocumented-shift) Tip coordinate,
% confirmed by cross-checking a sample file's affine center against
% Intraop_Data.xlsx's TipX/Y/Z (~0.1mm match) -- so this cache is in the
% SAME native/scrf-equivalent coordinate space as the PLIC fibre warps used
% everywhere else in this analysis; no extra registration step is needed.
%
% File format differs from the old EFields_OSS cache (see
% efield_fiber_max_gmfixed.m for the details this drove): 3-channel raw
% Ex/Ey/Ez as scaled int16 (no precomputed magnitude channel, scl_slope not
% auto-applied by niftiread), solved at a 1.0 mA reference current (not 7.0),
% window 71^3 @ ~0.4mm (not 75^3).
%
% Matching is EXACT (Label + Depth key, filenames parsed directly), unlike
% supp_wpa_vta_model.m's coordinate-nearest matching against the old cache's
% coarser per-patient/hemisphere/depth file set.
%
% Only 42 GM_fixed patient folders exist under this cache (intraop only --
% no postop equivalent yet), so this script covers intraop features only.

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT   = 'F:\IC-PAM\OGER_Analyse\Data';
lokas_root  = fullfile(DATA_ROOT, 'Imaging', 'Lokas');
bids_root   = 'G:\ICPAMv3backup\derivatives\leaddbs';
plic_dir    = fullfile(DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
gmfixed_dir = fullfile(DATA_ROOT, 'Efields', 'EFields_homogeneous_16082026', 'efields_intraop_GM_fixed');
REF_MA      = 1.0;
VTA_THRESH  = 0.2;   % same clinical VTA convention as supp_wpa_vta_model.m

settingsBase.pth_pamdata = fullfile(DATA_ROOT, 'KB_processed', 'PAM');

%% 1. Intraop raw loader (same custom reimplementation as the distance scripts)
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
fprintf('Intraop (custom loader): %d flat rows, %d trajectories.\n', height(IntraRaw), height(ovIntra));

%% 2. Per-patient-side: parse GM_fixed filenames (Label, Depth), warp PLIC, extract fiber_max
amps = 0.5:0.5:7;
nTraj = height(ovIntra);
wPAMpct = nan(nTraj, 10, numel(amps));
nMatched = 0;

pat = "4D_efield_model-ossdbs_Results_(?<hemi>lh|rh)_1\.0(?<label>[A-Z]+)_(?<depth>-?\d+\.?\d*)\.nii";

intraPats = unique(ovIntra.Code, 'stable');
t0 = tic;
for i = 1:numel(intraPats)
    p = intraPats(i);
    patDir = fullfile(gmfixed_dir, p);
    if ~isfolder(patDir)
        continue
    end
    d = dir(fullfile(patDir, '*.nii'));
    fn = string({d.name});
    tok = regexp(fn, pat, 'names');

    for sideTag2 = ["li", "re"]
        rows_side = find(ovIntra.Code == p & ovIntra.Side == sideTag2);
        if isempty(rows_side), continue; end
        hemi = "lh"; if sideTag2 == "re", hemi = "rh"; end
        sideTag = "left"; if sideTag2 == "re", sideTag = "right"; end

        fileHemi = strings(numel(fn),1); fileLabel = strings(numel(fn),1); fileDepth = nan(numel(fn),1);
        for f = 1:numel(fn)
            if isempty(tok{f}), continue; end
            fileHemi(f) = tok{f}.hemi; fileLabel(f) = tok{f}.label; fileDepth(f) = str2double(tok{f}.depth);
        end

        segs_native = [];
        bidsRecoFile = fullfile(bids_root, "sub-"+p, "reconstruction", "sub-"+p+"_desc-reconstruction.mat");
        useBids = isfile(bidsRecoFile);
        useClassic = ~useBids && isfile(fullfile(lokas_root, p, 'ea_reconstruction.mat'));
        for row = rows_side'
            m = fileHemi == hemi & fileLabel == string(ovIntra.Label(row)) & abs(fileDepth - ovIntra.Depth(row)) < 0.01;
            if sum(m) ~= 1, continue; end
            if ~useBids && ~useClassic, continue; end
            if isempty(segs_native)
                try
                    if useBids
                        segs_native = warp_all_plic_segments_to_native(fullfile(bids_root, "sub-"+p), plic_dir, char(sideTag));
                    else
                        segs_native = warp_all_plic_segments_to_native_classic(fullfile(lokas_root, p), plic_dir, char(sideTag));
                    end
                catch ME
                    fprintf('  WARN seg warp failed %s/%s: %s\n', p, sideTag, ME.message);
                    segs_native = {};
                    break
                end
            end
            if isempty(segs_native), continue; end
            fiber_max = efield_fiber_max_gmfixed(fullfile(patDir, fn(m)), segs_native);
            pct = vta_segment_pct(fiber_max, amps, REF_MA, VTA_THRESH);   % [10 x 14]
            wPAMpct(row,:,:) = pct;
            nMatched = nMatched + 1;
        end
    end
    if mod(i,10)==0
        fprintf('  ...%d/%d patients (%d trajectories matched so far, %.1f min elapsed)\n', ...
            i, numel(intraPats), nMatched, toc(t0)/60);
    end
end
fprintf('GM_fixed VTA features: %d / %d trajectories matched (%.1f min)\n', nMatched, nTraj, toc(t0)/60);

save(fullfile(repoRoot, 'supp_vta_gmfixed_features.mat'), 'ovIntra', 'IntraRaw', 'wPAMpct', 'amps', '-v7.3');
fprintf('Saved supp_vta_gmfixed_features.mat\n');
