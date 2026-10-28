function V = sample_efield_volume(niiFile, patpath, centre, halfSize, spacing, ampScale)
% sample_efield_volume  Sample |E| of a native-space (scrf) OSS-DBS 4D field on
% a regular MNI grid, for isosurfaces (VTA) in an MNI-space Lead-DBS scene.
%
%   V = sample_efield_volume(niiFile, patpath, centre, halfSize, spacing, ampScale)
%
%   centre   - MNI centre of the grid (mm), e.g. the active contact
%   halfSize - half edge length (mm), e.g. 7
%   spacing  - grid spacing (mm), e.g. 0.4
%   ampScale - current scaling relative to the 1 mA reference solve
%
%   V.X, V.Y, V.Z  meshgrid-style MNI coordinates (ny x nx x nz)
%   V.mag          |E| in V/m at ampScale (NaN outside the native field box)
%
% Each MNI grid point is mapped to scrf space with warp_tracts_to_native (the
% same call used for the VTA/E-field features and the meso panels); the native
% magnitude is interpolated trilinearly. Magnitude is invariant to the
% (near-rigid) warp, so no vector rotation is needed.

if nargin < 5 || isempty(spacing), spacing = 0.4; end
if nargin < 6 || isempty(ampScale), ampScale = 1; end
xs = centre(1)-halfSize:spacing:centre(1)+halfSize;
ys = centre(2)-halfSize:spacing:centre(2)+halfSize;
zs = centre(3)-halfSize:spacing:centre(3)+halfSize;
[X, Y, Z] = meshgrid(xs, ys, zs);
P = [X(:), Y(:), Z(:)];
if isempty(which('warp_tracts_to_native')), addpath('D:\StimFit_v2\Helpers'); end
N = warp_tracts_to_native(patpath, [P, (1:size(P,1))']); N = N(:,1:3);

info = niftiinfo(niiFile); v = double(niftiread(info));
if info.MultiplicativeScaling ~= 0, v = v*info.MultiplicativeScaling + info.AdditiveOffset; end
A = info.Transform.T';
assert(all(abs([A(1,2) A(1,3) A(2,1) A(2,3) A(3,1) A(3,2)]) < 1e-6), 'non-axis-aligned affine not supported');
sz = size(v); gx = A(1,4) + (0:sz(1)-1)*A(1,1); gy = A(2,4) + (0:sz(2)-1)*A(2,2); gz = A(3,4) + (0:sz(3)-1)*A(3,3);
[GX, GY, GZ] = ndgrid(gx, gy, gz);
magN = sqrt(sum(v.^2, 4));
Fi = griddedInterpolant(GX, GY, GZ, magN, 'linear', 'none');
m = Fi(N(:,1), N(:,2), N(:,3)) * ampScale;
V.X = X; V.Y = Y; V.Z = Z; V.mag = reshape(m, size(X)); V.spacing = spacing; V.ampScale = ampScale; V.file = niiFile;
end
