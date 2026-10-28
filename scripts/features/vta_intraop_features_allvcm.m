% vta_intraop_features_allvcm.m
%
% Extracts UNSHIFTED intraop fiber_max ([10 x 100] per trajectory) for all
% three volume-conductor models, as the intraop counterpart to
% vta_postop_features_allvcm.m.
%
% WHY UNSHIFTED: the 0.5mm tip-to-contact-centre correction is already part of
% the field generation -- efields_intraop_script/JR_intraop_VTAs_pipeline.py
% sets TipPosition = Tip + tip_shift before solving, so the solution is
% already centred on the contact. The pre-existing *_shifted_full checkpoints
% resample each fibre point by a further +0.5*unit(Tip-Tail), i.e. apply the
% same correction twice. Postop needs no shift at all (Lead-DBS
% reco.scrf.coords_mm are contact centres), so unshifted also keeps the two
% cohorts on one convention and matches the published analysis.
%
% Step 0 checks that all three caches share per-trajectory affines, which is
% what licenses treating the baked-in shift as common to all of them rather
% than specific to the GM_fixed delivery.
%
% Validation: the homogeneous output is compared cell-by-cell against the
% existing supp_wpa_vta_fibermax_gmfixed_full.mat (rows 1:352), which was
% built unshifted from the same cache.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
lokas_root = fullfile(DATA_ROOT, 'Imaging', 'Lokas');
bids_root = data_paths('bids_root');
plic_dir   = fullfile(DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
EF         = fullfile(DATA_ROOT, 'Efields');
VM_PER_VMM = 1000;   % efield_fiber_max_gmfixed returns V/mm; checkpoints are V/m

sets = { ...
  'homogeneous', fullfile(EF,'EFields_homogeneous_16082026','efields_intraop_GM_fixed'), 'supp_vta_fibermax_homog_intraop.mat'; ...
  'synthseg',    fullfile(EF,'EFields_synthseg','efields_intraop_synthseg'),             'supp_vta_fibermax_synthseg_intraop.mat'; ...
  'spm',         fullfile(EF,'EFields_SPM','efields_intraop_mixSpmAtlas'),               'supp_vta_fibermax_spm_intraop.mat'};

%% Step 0 -- do the three caches share geometry?
fprintf('=== affine agreement across the three intraop caches ===\n');
dref = dir(fullfile(sets{1,2}, '*', '*.nii'));
nChk = 0; nSame = 0;
for k = round(linspace(1, numel(dref), 8))
    [~, patName] = fileparts(dref(k).folder);
    rel = fullfile(patName, dref(k).name);
    T = {};
    ok = true;
    for s = 1:3
        f = fullfile(sets{s,2}, rel);
        if ~isfile(f), ok = false; break; end
        T{s} = niftiinfo(f).Transform.T;
    end
    if ~ok, continue; end
    nChk = nChk + 1;
    if isequal(round(T{1},4), round(T{2},4), round(T{3},4)), nSame = nSame + 1; end
end
fprintf('  %d/%d sampled trajectories have identical affines in all three caches\n', nSame, nChk);
if nChk > 0 && nSame < nChk
    fprintf('  WARNING: geometry differs between caches -- the baked-in shift may not be common\n');
end

%% Intraop trajectory scaffold (rows 1:352 of the pooled 528-row ordering)
Sf = load(fullfile(ckDir, 'supp_wpa_distance_train2_features.mat'));
ovIntra = Sf.ovIntra;
fprintf('\nIntraop scaffold: %d trajectories\n', height(ovIntra));

pat = "4D_efield_model-ossdbs_Results_(?<hemi>lh|rh)_1\.0(?<label>[A-Z]+)_(?<depth>-?\d+\.?\d*)\.nii";
sideIsRight = ismember(string(ovIntra.Side), ["re","right"]);

for s = 1:size(sets,1)
    tag = sets{s,1}; root = sets{s,2}; outf = sets{s,3};
    fprintf('\n################ %s ################\n', tag);
    fiberMaxAll = cell(528, 1);
    nOK = 0; nNoFile = 0; nNoSeg = 0; t0 = tic;
    segCache = containers.Map();
    for row = 1:height(ovIntra)
        code = string(ovIntra.Code(row));
        hemi = "lh"; sideTag = "left";
        if sideIsRight(row), hemi = "rh"; sideTag = "right"; end
        patDir = fullfile(root, code);
        if ~isfolder(patDir), nNoFile = nNoFile + 1; continue; end
        d = dir(fullfile(patDir, '*.nii'));
        fn = string({d.name});
        tok = regexp(fn, pat, 'names');
        hit = "";
        for f = 1:numel(fn)
            if isempty(tok{f}), continue; end
            if tok{f}.hemi == hemi && string(tok{f}.label) == string(ovIntra.Label(row)) ...
                    && abs(str2double(tok{f}.depth) - ovIntra.Depth(row)) < 0.01
                hit = fullfile(patDir, fn(f)); break;
            end
        end
        if hit == "", nNoFile = nNoFile + 1; continue; end
        segkey = code + "_" + sideTag;
        if ~isKey(segCache, segkey)
            segs = [];
            try
                segs = warp_all_plic_segments_to_native(char(fullfile(bids_root, "sub-"+code)), plic_dir, char(sideTag));
            catch
                try
                    segs = warp_all_plic_segments_to_native_classic(char(fullfile(lokas_root, code)), plic_dir, char(sideTag));
                catch ME
                    fprintf('  WARN seg warp failed %s: %s\n', segkey, ME.message);
                end
            end
            segCache(segkey) = segs;
        end
        segs = segCache(segkey);
        if isempty(segs), nNoSeg = nNoSeg + 1; continue; end
        fiberMaxAll{row} = VM_PER_VMM * efield_fiber_max_gmfixed(char(hit), segs);
        nOK = nOK + 1;
    end
    fprintf('  %s: %d/%d ok (%d no file, %d no segs, %.1f min)\n', ...
        tag, nOK, height(ovIntra), nNoFile, nNoSeg, toc(t0)/60);
    nz = fiberMaxAll(~cellfun(@isempty, fiberMaxAll));
    tmpv = cellfun(@(x) x(:), nz, 'UniformOutput', false);
    allv = vertcat(tmpv{:});
    fprintf('  scale: max=%.1f p99=%.1f median=%.2f (V/m)\n', max(allv), prctile(allv,99), median(allv));
    save(fullfile(ckDir, outf), 'fiberMaxAll', '-v7.3');

    if strcmp(tag, 'homogeneous')
        Sold = load(fullfile(ckDir, 'supp_wpa_vta_fibermax_gmfixed_full.mat'));
        old = Sold.fiberMaxAll; nEq = 0; nCmp = 0; mx = 0;
        for row = 1:352
            if isempty(old{row}) || isempty(fiberMaxAll{row}), continue; end
            nCmp = nCmp + 1;
            dv = max(abs(old{row}(:) - fiberMaxAll{row}(:)));
            mx = max(mx, dv);
            if dv < 1e-6, nEq = nEq + 1; end
        end
        fprintf('\n  *** VALIDATION vs existing unshifted GM-fixed checkpoint: %d/%d identical, max dev=%.3g ***\n', nEq, nCmp, mx);
    end
end
fprintf('\nintraop unshifted extraction done\n');
