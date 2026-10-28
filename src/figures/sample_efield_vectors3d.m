function Q = sample_efield_vectors3d(niiFile, patpath, centre, halfSize, spacing, ampScale)
% sample_efield_vectors3d  Sample the E-field VECTOR of a native-space (scrf)
% OSS-DBS 4D field on a regular MNI grid, with directions expressed in MNI axes.
%
%   Q = sample_efield_vectors3d(niiFile, patpath, centre, halfSize, spacing, ampScale)
%
%   Q.P    [N x 3] MNI positions,  Q.E [N x 3] field vectors in MNI axes (V/m at ampScale),
%   Q.mag  [N x 1] |E| (native magnitude), Q.grid size of the sampling grid
%
% Same chain as sample_efield_on_plane: MNI grid -> warp_tracts_to_native -> trilinear
% sampling of Ex/Ey/Ez; the local Jacobian d(native)/d(MNI) (finite differences on
% the grid) carries the direction back to MNI, the magnitude is kept from native space.

if nargin < 5 || isempty(spacing), spacing = 1.5; end
if nargin < 6 || isempty(ampScale), ampScale = 1; end
xs = centre(1)-halfSize:spacing:centre(1)+halfSize; ys = centre(2)-halfSize:spacing:centre(2)+halfSize; zs = centre(3)-halfSize:spacing:centre(3)+halfSize;
[X, Y, Z] = ndgrid(xs, ys, zs); sz = size(X);
P = [X(:), Y(:), Z(:)];
if isempty(which('warp_tracts_to_native')), addpath('D:\StimFit_v2\Helpers'); end
N = warp_tracts_to_native(patpath, [P, (1:size(P,1))']); N = N(:,1:3);
Ng = reshape(N, [sz 3]);

info = niftiinfo(niiFile); v = double(niftiread(info));
if info.MultiplicativeScaling ~= 0, v = v*info.MultiplicativeScaling + info.AdditiveOffset; end
A = info.Transform.T';
vsz = size(v); gx = A(1,4) + (0:vsz(1)-1)*A(1,1); gy = A(2,4) + (0:vsz(2)-1)*A(2,2); gz = A(3,4) + (0:vsz(3)-1)*A(3,3);
[GX, GY, GZ] = ndgrid(gx, gy, gz);
En = zeros(size(N));
for c = 1:3, Fi = griddedInterpolant(GX, GY, GZ, v(:,:,:,c), 'linear', 'none'); En(:,c) = Fi(N(:,1), N(:,2), N(:,3)); end
En(isnan(En)) = 0; mag = vecnorm(En, 2, 2);

% Jacobian d(native)/d(MNI): gradient of each native coordinate along the three grid axes
J = zeros(numel(X), 3, 3);
for c = 1:3
    [dx, dy, dz] = gradient(Ng(:,:,:,c), spacing, spacing, spacing);   % gradient: dim2 first (x in ndgrid = dim1) -> swap
    J(:, c, 1) = dy(:); J(:, c, 2) = dx(:); J(:, c, 3) = dz(:);           % columns: d/dMNIx, d/dMNIy, d/dMNIz
end
Em = zeros(size(En));
for i = 1:numel(X)
    d = squeeze(J(i,:,:)) \ En(i,:)';
    if norm(d) > 0, d = d / norm(d) * mag(i); end
    Em(i,:) = d';
end
Q.P = P; Q.E = Em * ampScale; Q.mag = mag * ampScale; Q.grid = sz; Q.spacing = spacing; Q.file = niiFile;
end
