function out = warp_plic_to_native(patpath, mniFile, cacheFile, force)
% WARP_PLIC_TO_NATIVE  Warp one PLIC/CST tract segment file (MNI space) to a
% patient's native space, caching the result so it is only computed once.
%
%   out = warp_plic_to_native(patpath, mniFile, cacheFile)
%   out = warp_plic_to_native(patpath, mniFile, cacheFile, true)  % force recompute
%
%   patpath   - path to the patient's Lead-DBS BIDS folder
%               (<bids_root>/sub-<id>), used by warp_tracts_to_native.m
%   mniFile   - path to the source MNI-space .mat (Sahin_CST/CSTdiv file:
%               fields fibers [Nx4] x,y,z,fiberID; idx; fourindex; ea_fibformat)
%   cacheFile - path to save/load the native-space result
%   force     - logical (default false); if true, recompute even if cacheFile exists
%
%   Output struct `out` has the same fields as the source file, with `fibers`
%   columns 1:3 replaced by native-space coordinates (column 4 = fiberID,
%   unchanged). Follows the same schema as this dataset's existing per-patient
%   warped-atlas caches (e.g. miscellaneous/invnorm_peterson/<lh|rh>/*.mat).
%
%   ── Space convention ─────────────────────────────────────────────────
%   Uses D:\StimFit_v2\Helpers\warp_tracts_to_native.m as-is, which lands in
%   the PRE-brainshift-correction native space (matches reco.scrf.coords_mm,
%   verified to ~3 micron precision -- see project memory
%   "project-lead-dbs-reconstruction-paths"). Brainshift correction was
%   deliberately deferred as a follow-up, not applied here -- contact
%   centroids used alongside this output must come from reco.scrf, NOT
%   reco.native, to stay in a consistent space.

if nargin < 4 || isempty(force)
    force = false;
end

if ~force && isfile(cacheFile)
    out = load(cacheFile);
    return
end

if isempty(which('warp_tracts_to_native'))
    addpath('D:\StimFit_v2\Helpers');
end

s = load(mniFile);
fibers_mni = s.fibers;
fibers_native = warp_tracts_to_native(patpath, fibers_mni(:,1:4));

out = s;
out.fibers = fibers_native;

cacheDir = fileparts(cacheFile);
if ~isempty(cacheDir) && ~isfolder(cacheDir)
    mkdir(cacheDir);
end
save(cacheFile, '-struct', 'out');
end
