function surface_coords = sensight_surface_centres(reco_mni, electrode_radius)
% sensight_surface_centres  Project Lead-DBS contact centroids to the
% electrode's outer cylinder surface (for Medtronic B33005 SenSight / B33015).
%
%   surface_coords = sensight_surface_centres(reco_mni)
%   surface_coords = sensight_surface_centres(reco_mni, electrode_radius)
%
%   reco_mni : struct with fields
%                coords_mm  {1×2 cell of [8×3]} — per-side contact centres
%                markers    struct array (1×2) with fields head, tail, x, y
%                           (lead axis endpoints + rotation reference points)
%   electrode_radius : scalar in mm (default 0.635 = B33005 outer radius)
%
%   Returns surface_coords — {1×2 cell} of [8×3] in MNI mm, where:
%     - directional contacts (idx 2..7) are radially projected from their
%       centroid to r = electrode_radius (keeps azimuth and z)
%     - ring contacts (idx 1 = tip, idx 8 = top) are returned as the point
%       on the lead axis at the contact's z
%
%   The directional-contact centroid that Lead-DBS stores in
%   reco.mni.coords_mm for a B33005 segment lies roughly 0.35 mm inside the
%   electrode surface (= centroid of a 120° cylindrical sector at r =
%   0.635 mm).  Shifting to the surface is what anatomy viewers typically
%   want for visualisation.

if nargin < 2 || isempty(electrode_radius)
    electrode_radius = 0.635;   % B33005 / B33015 outer radius (mm)
end

assert(iscell(reco_mni.coords_mm) && numel(reco_mni.coords_mm) == 2, ...
    'Expected reco.mni.coords_mm as {1×2 cell}');

directional_idx = 2:7;   % Medtronic B33005 / B33015 layout
surface_coords  = cell(1, 2);

for side = 1:2
    C   = reco_mni.coords_mm{side};      % [n × 3]
    m   = reco_mni.markers(side);
    if isempty(C) || size(C,1) < 8
        surface_coords{side} = C;
        continue
    end

    % Lead axis unit vector (head → tail)
    head = m.head(:)';
    tail = m.tail(:)';
    u_ax = tail - head;
    u_ax = u_ax / norm(u_ax);

    out = C;
    for k = 1:size(C,1)
        % Project contact centroid onto the lead axis
        p_axis = head + dot(C(k,:) - head, u_ax) * u_ax;
        v_r    = C(k,:) - p_axis;
        r_c    = norm(v_r);

        if ismember(k, directional_idx) && r_c > 1e-6
            % Radial unit vector, push to the cylinder surface
            u_r     = v_r / r_c;
            out(k,:) = p_axis + electrode_radius * u_r;
        else
            % Ring contact (idx 1, 8) or degenerate r: stay on the axis
            out(k,:) = p_axis;
        end
    end
    surface_coords{side} = out;
end
end
