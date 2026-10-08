function segs_native = warp_all_plic_segments_to_native(patpath, plic_mni_dir, sideTag, force)
% WARP_ALL_PLIC_SEGMENTS_TO_NATIVE  Warp all 10 CSTd/PLIC segments for one
% patient/side to native space in a single batched call, caching each
% segment individually so later runs never recompute.
%
%   segs_native = warp_all_plic_segments_to_native(patpath, plic_mni_dir, sideTag)
%   segs_native = warp_all_plic_segments_to_native(patpath, plic_mni_dir, sideTag, force)
%
%   patpath      - path to the patient's Lead-DBS BIDS folder (<bids_root>/sub-<id>)
%   plic_mni_dir - folder containing CSTd_<k>_<left|right>.mat (Sahin_CST, MNI space)
%   sideTag      - 'left' or 'right' (selects which MNI source files to warp)
%   force        - logical (default false); recompute even if cache exists
%
%   Output segs_native{k} is a [Nx4] native-space fibers array (x,y,z,fiberID)
%   for segment k = 1..10 (CSTd_k numbering: 1 = distal, 10 = proximal --
%   see run_all.m's back-projection comment; CSTd_k == Seg_(11-k) in the
%   Roman-numeral connectome naming used elsewhere in this project).
%
%   Caches to <patpath>/miscellaneous/invnorm_sahin_cst/<lh|rh>/CSTd_<k>.mat,
%   matching this dataset's existing per-patient warped-atlas convention
%   (miscellaneous/invnorm_peterson/<lh|rh>/*.mat etc). Warping is batched
%   (all 10 segments' fibers concatenated into one warp_tracts_to_native
%   call) because the 10 segments are a disjoint partition of the same
%   1000 streamlines (100 whole streamlines each, no shared fiber IDs) --
%   see project memory on the Sahin_CST/CSTdiv segment definition.

if nargin < 4 || isempty(force)
    force = false;
end

switch sideTag
    case 'left',  hemDir = 'lh';
    case 'right', hemDir = 'rh';
    otherwise, error('warp_all_plic_segments_to_native:badSide', 'sideTag must be ''left'' or ''right''.');
end

cacheDir = fullfile(patpath, 'miscellaneous', 'invnorm_sahin_cst', hemDir);
cacheFiles = arrayfun(@(k) fullfile(cacheDir, sprintf('CSTd_%d.mat', k)), 1:10, 'UniformOutput', false);

if ~force && all(cellfun(@isfile, cacheFiles))
    segs_native = cellfun(@(f) getfield(load(f), 'fibers'), cacheFiles, 'UniformOutput', false); %#ok<GFLD>
    return
end

% Load all 10 MNI segments and concatenate, tagging each point with its
% segment index in an extra column so the single batched warp can be split
% back apart afterwards.
mniFiles = arrayfun(@(k) fullfile(plic_mni_dir, sprintf('CSTd_%d_%s.mat', k, sideTag)), 1:10, 'UniformOutput', false);
srcs = cellfun(@load, mniFiles, 'UniformOutput', false);

allFibers = [];
segTag    = [];
for k = 1:10
    allFibers = [allFibers; srcs{k}.fibers(:,1:4)]; %#ok<AGROW>
    segTag    = [segTag; repmat(k, size(srcs{k}.fibers,1), 1)]; %#ok<AGROW>
end

if isempty(which('warp_tracts_to_native'))
    addpath('D:\StimFit_v2\Helpers');
end
fibers_native_all = warp_tracts_to_native(patpath, allFibers);

if ~isfolder(cacheDir)
    mkdir(cacheDir);
end

segs_native = cell(1, 10);
for k = 1:10
    mask = (segTag == k);
    fibers = fibers_native_all(mask, :); %#ok<NASGU>
    out = srcs{k};
    out.fibers = fibers_native_all(mask, :);
    save(cacheFiles{k}, '-struct', 'out');
    segs_native{k} = out.fibers;
end
end
