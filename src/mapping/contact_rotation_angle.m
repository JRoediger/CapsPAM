function angle_deg = contact_rotation_angle(facing_vec, axis_vec, ref_vec, mirrorLeft)
% CONTACT_ROTATION_ANGLE  Signed rotation angle (deg, 0-360) of a contact's
% facing direction relative to a reference direction, measured in the plane
% perpendicular to the lead axis.
%
%   angle_deg = contact_rotation_angle(facing_vec, axis_vec, ref_vec, mirrorLeft)
%
%   facing_vec : [Nx3] unit facing vector(s), e.g. from contact_facing_directions
%   axis_vec   : [1x3] lead axis unit vector (head -> tail)
%   ref_vec    : [1x3] reference direction, same space as facing_vec
%                (default [0 1 0] = MNI anterior)
%   mirrorLeft : logical scalar (default false). Pass true when this call is
%                for a LEFT-hemisphere electrode and the result will be
%                pooled/compared with right-hemisphere angles.
%
%   0 deg means the contact faces ref_vec exactly. Sign/direction of
%   increasing angle follows the right-hand rule about axis_vec (from
%   ref_vec towards facing_vec), analogous to Lead-DBS's ea_calc_rotation.m.
%   NaN rows in facing_vec (ring contacts) return NaN.
%
%   ── Hemisphere mirroring ────────────────────────────────────────────────
%   This right-hand-rule convention is computed in absolute MNI coordinates
%   and does NOT know which hemisphere it's on. Because ref_vec (anterior)
%   is a pure +y vector, rotating towards +x always gives a negative angle
%   and towards -x a positive one, regardless of side -- but +x is LATERAL
%   on the right (x>0) and MEDIAL on the left (x<0). So the same raw angle
%   means opposite anatomical directions on the two sides: e.g. "medial"
%   comes out as ~+90 deg on the right but ~-90 deg (270 deg) on the left.
%   Any analysis that pools both hemispheres (a circular regression, a
%   polar plot, a ranking test) must correct for this or it will dilute or
%   invert real directional signal -- pass mirrorLeft=true for left-side
%   calls to express the result in right-hemisphere-equivalent convention
%   (equivalent to negating the angle: mod(-angle, 360)). Angles measured
%   purely against anterior itself (0 deg) are unaffected either way, since
%   0 deg is its own mirror image -- this is why validating against
%   contacts 2/5 facing anterior does NOT catch a missing mirror correction.

if nargin < 3 || isempty(ref_vec)
    ref_vec = [0 1 0];
end
if nargin < 4 || isempty(mirrorLeft)
    mirrorLeft = false;
end

axis_vec = axis_vec(:)' / norm(axis_vec(:)');

% Reference direction projected into the plane perpendicular to the axis
ref_perp = ref_vec - dot(ref_vec, axis_vec) * axis_vec;
ref_perp = ref_perp / norm(ref_perp);

n = size(facing_vec, 1);
angle_deg = nan(n, 1);

for i = 1:n
    fv = facing_vec(i,:);
    if any(isnan(fv))
        continue
    end
    fv_perp = fv - dot(fv, axis_vec) * axis_vec;
    if norm(fv_perp) < 1e-6
        continue
    end
    fv_perp = fv_perp / norm(fv_perp);

    s = dot(cross(ref_perp, fv_perp), axis_vec);
    c = dot(ref_perp, fv_perp);
    a = rad2deg(atan2(s, c));
    if mirrorLeft
        a = -a;
    end
    angle_deg(i) = mod(a, 360);
end
end
