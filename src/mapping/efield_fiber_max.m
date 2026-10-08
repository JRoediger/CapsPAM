function fiber_max = efield_fiber_max(nii_file, segs_native)
% EFIELD_FIBER_MAX  Per-fiber peak E-field magnitude (channel 1) for each of
% 10 PLIC/CSTd segments, sampled from a single-trajectory OSS-DBS E-field
% solution.
%
%   fiber_max = efield_fiber_max(nii_file, segs_native)
%
%   nii_file    - path to an EFields_OSS *_E_field_solution_7.0<label><depth>.nii
%                 file: a local [75x75x75x4] window (0.4mm iso) centred on the
%                 stimulating contact, solved at a 7 mA reference current.
%                 Channel 1 is the field MAGNITUDE (verified: channel 1 is
%                 non-negative everywhere and equals sqrt(ch2^2+ch3^2+ch4^2)
%                 to within 0.09, i.e. float rounding, across multiple files
%                 checked -- so channels 2:4 are the Ex/Ey/Ez vector
%                 components and channel 1 is their precomputed norm; using
%                 channel 1 directly here rather than recomputing it).
%   segs_native - {1x10} cell of [Nx4] native-space fibers (x,y,z,fiberID),
%                 e.g. from warp_all_plic_segments_to_native(_classic).m,
%                 in the SAME native-space convention as nii_file (both are
%                 anchored to reco.scrf-equivalent coordinates — see the
%                 xlsx-Tip-vs-window-centre validation in project notes).
%
%   Returns fiber_max — [10 x 100] matrix, fiber_max(k,id) = the maximum
%   field magnitude (at the 7 mA reference current) among the sample points
%   of fibre `id` in segment k that fall inside the local window. Fibres
%   with no in-window points get 0 (equivalent to "far from any field here").
%
%   ── Why store the per-fiber max, not a VTA percentage directly ──────────
%   The field scales linearly with current (OSS-DBS's volume conductor is a
%   linear passive medium), so the field at any amplitude A in [0.5,7] mA is
%   fiber_max * (A/7.0). A segment's VTA-based activation percentage at a
%   0.2 V/mm threshold and amplitude A is then, in one vectorised step:
%       pct_k(A) = 100 * mean(fiber_max(k,:) >= 0.2 * 7.0 / A)
%   Storing fiber_max once per trajectory (not per amplitude step) avoids
%   recomputing the 75^3 mask 14 times.

info = niftiinfo(nii_file);
img  = niftiread(nii_file);
aff  = info.Transform.T';
invaff = inv(aff);
mag3 = double(img(:,:,:,1));
sz   = size(mag3);

nSeg = numel(segs_native);
fiber_max = zeros(nSeg, 100);

for k = 1:nSeg
    fibs = segs_native{k};
    n = size(fibs, 1);
    vox = (invaff * [fibs(:,1:3)'; ones(1, n)])';   % 0-based voxel coords
    vox = round(vox(:,1:3));
    inb = all(vox >= 0, 2) & vox(:,1) < sz(1) & vox(:,2) < sz(2) & vox(:,3) < sz(3);

    vals = nan(n, 1);
    lin  = sub2ind(sz, vox(inb,1)+1, vox(inb,2)+1, vox(inb,3)+1);
    vals(inb) = mag3(lin);

    fiberID = fibs(:,4);
    for id = 1:100
        v = vals(fiberID == id);
        v = v(~isnan(v));
        if ~isempty(v)
            fiber_max(k, id) = max(v);
        end
    end
end
end
