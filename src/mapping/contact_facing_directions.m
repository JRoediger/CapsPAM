function facing = contact_facing_directions(reco_mni)
% CONTACT_FACING_DIRECTIONS  Per-contact radial "facing" unit vectors for a
% directional lead (Medtronic B33005/B33015 SenSight), in MNI space.
%
%   facing = contact_facing_directions(reco_mni)
%
%   reco_mni : struct with fields
%                coords_mm  {1x2 cell of [8x3]} - per-side contact centres
%                markers    struct array (1x2) with fields head, tail
%                           (lead axis endpoints)
%
%   Returns facing -- {1x2 cell} of [8x3] unit vectors, in the plane
%   perpendicular to the lead axis, pointing from the axis out through each
%   directional contact's centroid (idx 2..7). Ring contacts (idx 1, 8) have
%   no meaningful facing direction and are returned as NaN rows.
%
%   Reuses the axis-projection / radial-vector logic already used in
%   sensight_surface_centres.m to keep the two geometrically consistent.

directional_idx = 2:7;   % Medtronic B33005 / B33015 layout
facing = cell(1, 2);

for side = 1:2
    C = reco_mni.coords_mm{side};
    m = reco_mni.markers(side);
    if isempty(C) || size(C,1) < 8
        facing{side} = nan(size(C,1), 3);
        continue
    end

    head = m.head(:)';
    tail = m.tail(:)';
    u_ax = tail - head;
    u_ax = u_ax / norm(u_ax);

    out = nan(size(C,1), 3);
    for k = 1:size(C,1)
        p_axis = head + dot(C(k,:) - head, u_ax) * u_ax;
        v_r    = C(k,:) - p_axis;
        r_c    = norm(v_r);

        if ismember(k, directional_idx) && r_c > 1e-6
            out(k,:) = v_r / r_c;
        end
    end
    facing{side} = out;
end
end
