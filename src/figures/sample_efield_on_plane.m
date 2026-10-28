function F = sample_efield_on_plane(niiFile, patpath, zPlane, xLim, yLim, spacing, ampScale)
% sample_efield_on_plane  Sample a native-space (scrf) OSS-DBS 4D E-field on
% an axial MNI plane, returning in-plane vectors expressed in MNI axes.
%
%   F = sample_efield_on_plane(niiFile, patpath, zPlane, xLim, yLim, spacing, ampScale)
%
%   niiFile  - sub-<id>_sim-4D_efield_model-ossdbs_hemi-<L|R>_desc-C<k>.nii
%              (71x71x71x3 scaled int16, Ex/Ey/Ez in V/m at 1 mA, scrf space)
%   patpath  - Lead-DBS BIDS patient folder (<bids_root>/sub-<id>)
%   zPlane   - MNI z of the axial plane (mm)
%   xLim,yLim- MNI extent of the grid (mm)
%   spacing  - grid spacing (mm), e.g. 0.25
%   ampScale - current scaling (field is linear in current; 3 for 3 mA)
%
%   F.X, F.Y        MNI grid (ndgrid-style, ny x nx)
%   F.Ex,F.Ey,F.Ez  field components in MNI axes (V/m at ampScale)
%   F.mag           |E| (native magnitude, unaffected by the warp)
%   F.native        native (scrf) coordinates of every grid point (ny x nx x 3)
%
% Method: every MNI grid point is mapped to scrf space with the same
% warp_tracts_to_native call the PAM/VTA feature extraction uses, the native
% field is sampled by trilinear interpolation, and the vector direction is
% carried back to MNI with the local Jacobian of the mapping (finite
% differences on the grid and a second plane dz above). Magnitude is kept
% from native space; only the direction is rotated.

if nargin < 6 || isempty(spacing), spacing = 0.25; end
if nargin < 7 || isempty(ampScale), ampScale = 1; end

xs = xLim(1):spacing:xLim(2); ys = yLim(1):spacing:yLim(2);
[X, Y] = meshgrid(xs, ys); ny = numel(ys); nx = numel(xs);
dz = 0.5;
P0 = [X(:), Y(:), zPlane*ones(numel(X),1)];
P1 = [X(:), Y(:), (zPlane+dz)*ones(numel(X),1)];
ids = (1:size(P0,1))';
if isempty(which('warp_tracts_to_native')), addpath('D:\StimFit_v2\Helpers'); end
N0 = warp_tracts_to_native(patpath, [P0, ids]); N0 = N0(:,1:3);
N1 = warp_tracts_to_native(patpath, [P1, ids]); N1 = N1(:,1:3);
N0g = reshape(N0, ny, nx, 3); N1g = reshape(N1, ny, nx, 3);

% ---- native field ----
info = niftiinfo(niiFile); v = double(niftiread(info));
if info.MultiplicativeScaling ~= 0, v = v*info.MultiplicativeScaling + info.AdditiveOffset; end
T = info.Transform.T; A = T';                     % A * [i;j;k;1] (0-based) = mm
assert(all(abs([A(1,2) A(1,3) A(2,1) A(2,3) A(3,1) A(3,2)]) < 1e-6), 'non-axis-aligned affine not supported');
sz = size(v); gx = A(1,4) + (0:sz(1)-1)*A(1,1); gy = A(2,4) + (0:sz(2)-1)*A(2,2); gz = A(3,4) + (0:sz(3)-1)*A(3,3);
[GX, GY, GZ] = ndgrid(gx, gy, gz);
En = nan(size(N0));
for c = 1:3
    Fi = griddedInterpolant(GX, GY, GZ, v(:,:,:,c), 'linear', 'none');
    En(:,c) = Fi(N0(:,1), N0(:,2), N0(:,3));
end
En(isnan(En)) = 0;
mag = vecnorm(En, 2, 2);

% ---- Jacobian d(native)/d(MNI) per grid point ----
[dNx_dx, dNx_dy] = deal(zeros(ny,nx,3));
for c = 1:3
    [gxc, gyc] = gradient(N0g(:,:,c), spacing, spacing);   % d/dx along columns, d/dy along rows
    dNx_dx(:,:,c) = gxc; dNx_dy(:,:,c) = gyc;
end
dN_dz = (N1g - N0g) / dz;
Em = zeros(size(En));
for i = 1:numel(X)
    [r, cc] = ind2sub([ny nx], i);
    J = [squeeze(dNx_dx(r,cc,:)), squeeze(dNx_dy(r,cc,:)), squeeze(dN_dz(r,cc,:))];
    d = J \ En(i,:)';                     % direction in MNI axes
    if norm(d) > 0, d = d / norm(d) * mag(i); end
    Em(i,:) = d';
end
Em = Em * ampScale; mag = mag * ampScale;

F.X = X; F.Y = Y; F.z = zPlane; F.spacing = spacing; F.ampScale = ampScale;
F.Ex = reshape(Em(:,1), ny, nx); F.Ey = reshape(Em(:,2), ny, nx); F.Ez = reshape(Em(:,3), ny, nx);
F.mag = reshape(mag, ny, nx); F.native = N0g; F.file = niiFile;
F.maxNative = max(vecnorm(reshape(v,[],3),2,2)) * ampScale;
end
