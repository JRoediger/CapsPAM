function fibers_native = warp_tracts_to_native(patpath, fibers_mni)
% WARP_TRACTS_TO_NATIVE  Warp tractography streamline points (MNI mm, as in a
% Lead-DBS connectome .mat `fibers` array) into a patient's native space using
% the patient's Lead-DBS forward transform (ea_map_coords).
%
% Vendored into CapsPAM on 28 Oct 2026 (Stage B, approved by J. Roediger) from
% D:\StimFit_v2\Helpers\warp_tracts_to_native.m (StimFit v2, J. Roediger); the
% code is unchanged, only the StimFit-specific history notes in the header were
% shortened. Callers in CapsPAM: src/mapping/warp_all_plic_segments_to_native.m,
% src/mapping/warp_plic_to_native.m, src/figures/sample_efield_on_plane.m,
% sample_efield_volume.m, sample_efield_vectors3d.m (feature extraction for the
% ablation analysis and the Suppl. Fig. 7 scene). Requires Lead-DBS on the path
% (ea_space, ea_get_affine, ea_map_coords) and a BIDS patient folder containing
% the forwardTransform files.
%
% Inputs
%   patpath    - path to the patient folder (<bids_root>/sub-<id>)
%   fibers_mni - (N x 4) raw connectome fibers array: x,y,z,fiberID (MNI mm)
%
% Output
%   fibers_native - (N x 4) same fiberID column, warped x,y,z (native mm)

mni_ref = [ea_space, 't2.nii'];
aff     = ea_get_affine(mni_ref);
to_vx   = @(mm) aff \ [mm'; ones(1, size(mm,1))];

stub = [char(patpath), filesep, 'forwardTransform'];

coords_native = ea_map_coords(to_vx(fibers_mni(:,1:3)), mni_ref, stub)';

fibers_native = [coords_native, fibers_mni(:,4)];
end
