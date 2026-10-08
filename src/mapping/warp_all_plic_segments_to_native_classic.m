function segs_native = warp_all_plic_segments_to_native_classic(patpath, plic_mni_dir, sideTag, force)
% WARP_ALL_PLIC_SEGMENTS_TO_NATIVE_CLASSIC  Classic (pre-BIDS) Lead-DBS
% folder equivalent of warp_all_plic_segments_to_native.m -- for patients
% that only have a legacy Lokas-style folder (ea_reconstruction.mat,
% glanatComposite.nii.gz), not a BIDS derivatives entry.
%
%   segs_native = warp_all_plic_segments_to_native_classic(patpath, plic_mni_dir, sideTag)
%
%   patpath      - classic Lead-DBS patient folder
%                  (e.g. F:\IC-PAM\OGER_Analyse\Data\Imaging\Lokas\<code>)
%   plic_mni_dir - folder containing CSTd_<k>_<left|right>.mat (Sahin_CST, MNI space)
%   sideTag      - 'left' or 'right'
%   force        - logical (default false); recompute even if cache exists
%
%   Output/caching/segment numbering identical to
%   warp_all_plic_segments_to_native.m -- see that function's header.
%   Uses warp_points_classic_ants.m (validated to 0.0001 mm against the
%   BIDS warp_tracts_to_native.m pipeline on a patient with both folder
%   types -- see project memory) instead of warp_tracts_to_native.m.

if nargin < 4 || isempty(force)
    force = false;
end
patpath = char(patpath);   % older Lead-DBS code expects char, not MATLAB string

switch sideTag
    case 'left',  hemDir = 'lh';
    case 'right', hemDir = 'rh';
    otherwise, error('warp_all_plic_segments_to_native_classic:badSide', 'sideTag must be ''left'' or ''right''.');
end

cacheDir = fullfile(patpath, 'miscellaneous', 'invnorm_sahin_cst', hemDir);
cacheFiles = arrayfun(@(k) fullfile(cacheDir, sprintf('CSTd_%d.mat', k)), 1:10, 'UniformOutput', false);

if ~force && all(cellfun(@isfile, cacheFiles))
    segs_native = cellfun(@(f) getfield(load(f), 'fibers'), cacheFiles, 'UniformOutput', false); %#ok<GFLD>
    return
end

mniFiles = arrayfun(@(k) fullfile(plic_mni_dir, sprintf('CSTd_%d_%s.mat', k, sideTag)), 1:10, 'UniformOutput', false);
srcs = cellfun(@load, mniFiles, 'UniformOutput', false);

allFibers = [];
segTag    = [];
for k = 1:10
    allFibers = [allFibers; srcs{k}.fibers(:,1:4)]; %#ok<AGROW>
    segTag    = [segTag; repmat(k, size(srcs{k}.fibers,1), 1)]; %#ok<AGROW>
end

warped_xyz = warp_points_classic_ants(patpath, double(allFibers(:,1:3)), false);
fibers_native_all = [warped_xyz, allFibers(:,4)];

if ~isfolder(cacheDir)
    mkdir(cacheDir);
end

segs_native = cell(1, 10);
for k = 1:10
    mask = (segTag == k);
    out = srcs{k};
    out.fibers = fibers_native_all(mask, :);
    save(cacheFiles{k}, '-struct', 'out');
    segs_native{k} = out.fibers;
end
end
