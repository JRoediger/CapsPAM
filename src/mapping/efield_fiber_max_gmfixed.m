function fiber_max = efield_fiber_max_gmfixed(nii_file, segs_native)
% EFIELD_FIBER_MAX_GMFIXED  Per-fiber peak E-field magnitude for each of 10
% PLIC/CSTd segments, sampled from the NEW (2026-08-16, "GM_fixed") intraop
% OSS-DBS E-field cache -- a differently-formatted regeneration of the same
% quantity efield_fiber_max.m reads from the old EFields_OSS cache.
%
%   fiber_max = efield_fiber_max_gmfixed(nii_file, segs_native)
%
%   nii_file    - path to a 4D_efield_model-ossdbs_Results_<lh|rh>_1.0<label>_
%                 <depth>.nii file: [71x71x71x3] window (~0.4x0.4x0.386mm),
%                 centred on the TIP-SHIFTED electrode position (see below),
%                 solved at a 1.0 mA reference current. UNLIKE the old cache,
%                 there is no precomputed magnitude channel -- all 3 channels
%                 are the raw Ex/Ey/Ez components, stored as scaled int16
%                 (scl_slope in the header; niftiread does NOT auto-apply
%                 NIfTI scl_slope/scl_inter, verified directly: class(img)
%                 comes back int16 with values hitting the literal int16
%                 range, e.g. 32767 -- so this function applies scl_slope
%                 manually before computing the magnitude).
%
%   ── The "GM_fixed" correction, confirmed from source ────────────────────
%   efields_intraop_script/JR_intraop_VTAs_pipeline.py's get_unit_directions()
%   computes tip_shift = -0.5 * unit(Tail-Tip) and sets the simulated
%   electrode's TipPosition to Tip+tip_shift -- i.e. this E-field cache was
%   already generated with the SAME 0.5mm tip-to-contact-center correction
%   independently derived for the pure-distance model
%   (see supp_distance_tip_correction_features.m / project memory). This is
%   the "corrected" counterpart to the OLD EFields_OSS cache (which, per
%   supp_wpa_vta_model.m's intraop matching, used the raw Tip coordinate
%   directly).
%
%   segs_native - {1x10} cell of [Nx4] native-space fibers (x,y,z,fiberID),
%                 same convention as efield_fiber_max.m.
%
%   Returns fiber_max — [10 x 100] matrix of per-fiber peak field magnitude
%   (V/mm, at the 1.0 mA reference current -- see unit note below). Fibres
%   with no in-window sample point get 0.
%
%   ── Units: V/m in the file, converted here to V/mm ──────────────────────
%   ea_get_4Dfield_from_csv.m (the Lead-DBS helper that wrote this cache)
%   caps each raw component at 1000.0 before int16-quantizing -- and a
%   sample file's post-scl_slope component/magnitude values top out right
%   at that boundary (~1000-1130), which only makes physical sense as V/m
%   (SI, OSS-DBS's native output unit): a point-source back-of-envelope
%   check (I=1mA, sigma=0.2 S/m, r=1mm -> E=I/(4*pi*sigma*r^2)=0.4 V/mm=
%   400 V/m) lands within an order of magnitude of this file's near-field
%   values in V/m, but is ~400x smaller than treating them as V/mm would
%   imply. The OLD EFields_OSS cache (efield_fiber_max.m) is genuinely in
%   V/mm already (double datatype, no cap, max ~24 at 7mA -- consistent
%   with V/mm for a much less concentrated clinical DBS contact). Divide by
%   1000 here so this function's output and threshold convention match the
%   old cache's V/mm units (and vta_segment_pct.m's documented threshold).

info = niftiinfo(nii_file);
img  = niftiread(nii_file);
aff  = info.Transform.T';
invaff = inv(aff);
slope = info.raw.scl_slope;
if slope == 0, slope = 1; end   % NIfTI convention: slope==0 means "no scaling"

VM_TO_VMM = 1e-3;
mag3 = VM_TO_VMM * slope * sqrt(double(img(:,:,:,1)).^2 + double(img(:,:,:,2)).^2 + double(img(:,:,:,3)).^2);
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
