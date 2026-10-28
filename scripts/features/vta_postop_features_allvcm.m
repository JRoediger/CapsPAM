% vta_postop_features_allvcm.m
%
% Extracts per-fibre peak E-field (fiber_max, [10 x 100] per trajectory) for
% the POSTOP cohort from all three newly-delivered volume-conductor models:
%   homogeneous (GM conductivity, CC4)  - EFields_homogeneous_16082026
%   SynthSeg segmentation               - EFields_synthseg
%   SPM segmentation (= published PAM)  - EFields_SPM
%
% WHY THIS EXISTS: the previous postop field analyses used either (a) the
% EFields_OSS_homogeneous_postop_5mA export, which is a DIFFERENT solve on a
% different grid and saturates at 1000 V/m, or (b) the SPM postop fields --
% and supp_wpa_vta_fibermax_gmfixed_full.mat's postop half was verified to be
% byte-identical to supp_wpa_vta_fibermax_spm_postop_full.mat, i.e. the
% "homogeneous" train=2 postop numbers were actually computed on SPM fields.
% This script extracts each VCM's own postop fields from the desc-C archives.
%
% FORMAT (all three sets, confirmed by probe_postop_efields.m): per-contact
% sub-<Code>_sim-4D_efield_model-ossdbs_hemi-<L|R>_desc-C<1-8>.nii,
% [71x71x71x3] raw Ex/Ey/Ez as scaled int16 (scl_slope in header, NOT applied
% by niftiread), voxel ~0.4x0.4x0.414mm, native/scrf-equivalent space,
% solved at a 1.0 mA reference current (inferred in probe_ref_current.m: the
% magnitude distribution matches the known-1.0mA intraop GM_fixed cache to
% within a few percent -- max 1223 vs 1188, p99 36.8 vs 39.5 V/m).
%
% UNITS: stored in V/m to match every existing fiber_max checkpoint in this
% project (verified: all have max ~1400-1700, p99 ~200-300). efield_fiber_max_gmfixed
% returns V/mm, so its output is multiplied by 1000 here. The SPM extraction
% is validated cell-by-cell against the existing SPM checkpoint to confirm
% both this convention and the whole geometry/space chain.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
lokas_root = fullfile(DATA_ROOT, 'Imaging', 'Lokas');
bids_root = data_paths('bids_root');
plic_dir   = fullfile(DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
EF         = fullfile(DATA_ROOT, 'Efields');
VM_PER_VMM = 1000;

sets = { ...
  'homog',    fullfile(EF,'EFields_homogeneous_16082026','postop_extracted'), 'supp_vta_fibermax_homog_postop.mat'; ...
  'synthseg', fullfile(EF,'EFields_synthseg','postop_extracted'),             'supp_vta_fibermax_synthseg_postop.mat'; ...
  'spm',      fullfile(EF,'EFields_SPM','postop_extracted'),                  'supp_vta_fibermax_spm_postop_reextract.mat'};

% Canonical 528-row ordering, reused from the existing checkpoint so every
% new extraction stays index-aligned with all prior work (postop = 353:528).
Sref = load(fullfile(ckDir, 'supp_wpa_vta_fibermax_spm_postop_full.mat'));
ov_post = Sref.ov_post;
postIdx = find(double(ov_post.cond) == 1);
fprintf('Canonical table: %d rows, postop block %d:%d (%d trajectories)\n', ...
    height(ov_post), postIdx(1), postIdx(end), numel(postIdx));

segCache = containers.Map();
for s = 1:size(sets,1)
    tag = sets{s,1}; fdir = sets{s,2}; outf = sets{s,3};
    fprintf('\n================ %s ================\n', tag);
    fiberMaxAll = cell(height(ov_post), 1);
    nOK = 0; nNoFile = 0; nNoSeg = 0; t0 = tic;
    for ii = 1:numel(postIdx)
        i = postIdx(ii);
        code = string(ov_post.Code(i));
        side = string(ov_post.Side(i));
        contact = double(string(ov_post.Contact(i)));
        hemi = 'L'; if strcmpi(side,'right'), hemi = 'R'; end
        f = fullfile(fdir, sprintf('sub-%s_sim-4D_efield_model-ossdbs_hemi-%s_desc-C%d.nii', code, hemi, contact));
        if ~isfile(f), nNoFile = nNoFile + 1; continue; end
        segkey = code + "_" + side;
        if ~isKey(segCache, segkey)
            segs = [];
            try
                segs = warp_all_plic_segments_to_native(char(fullfile(bids_root, "sub-"+code)), plic_dir, char(side));
            catch
                try
                    segs = warp_all_plic_segments_to_native_classic(char(fullfile(lokas_root, code)), plic_dir, char(side));
                catch ME
                    fprintf('  WARN seg warp failed %s: %s\n', segkey, ME.message);
                end
            end
            segCache(segkey) = segs;
        end
        segs = segCache(segkey);
        if isempty(segs), nNoSeg = nNoSeg + 1; continue; end
        fiberMaxAll{i} = VM_PER_VMM * efield_fiber_max_gmfixed(f, segs);
        nOK = nOK + 1;
    end
    fprintf('  %s: %d/%d ok (%d missing nii, %d missing segs, %.1f min)\n', ...
        tag, nOK, numel(postIdx), nNoFile, nNoSeg, toc(t0)/60);
    v = cell2mat(cellfun(@(x) x(:)', fiberMaxAll(~cellfun(@isempty,fiberMaxAll)), 'uni', 0));
    fprintf('  scale check: max=%.3f p99=%.3f median=%.3f (V/m)\n', max(v), prctile(v,99), median(v));
    save(fullfile(ckDir, outf), 'fiberMaxAll', 'ov_post', '-v7.3');
    fprintf('  saved %s\n', outf);

    if strcmp(tag,'spm')   % correctness anchor
        old = Sref.fiberMaxAll; nEq = 0; nCmp = 0; maxdev = 0;
        for ii = 1:numel(postIdx)
            i = postIdx(ii);
            if isempty(old{i}) || isempty(fiberMaxAll{i}), continue; end
            nCmp = nCmp + 1;
            d = max(abs(old{i}(:) - fiberMaxAll{i}(:)));
            maxdev = max(maxdev, d);
            if d < 1e-6, nEq = nEq + 1; end
        end
        fprintf('\n  *** VALIDATION vs existing SPM checkpoint: %d/%d cells identical, max abs dev = %.3g ***\n', nEq, nCmp, maxdev);
    end
end
fprintf('\nall postop VCM extractions done\n');
