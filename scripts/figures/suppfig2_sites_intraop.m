% suppfig2_sites_intraop.m
%
% Add intraoperative stimulation-site MNI coordinates to an already-open
% Lead-DBS scene, as blue spheres (cohort colour).  Intended workflow:
%
%   1. Open Lead-DBS → Run (without selecting a patient) so that an
%      MNI-space scene with default atlas (STN, GPi, GPe, RN) is shown.
%   2. Tweak the atlas appearance to taste (outline-only is cleanest —
%      see the recipe in plotspheres_example.m:19–22).
%   3. Run this script from the repo root.
%   4. Rotate to dorsal  (view(0, 90)) → screenshot → "panel a" / "panel c".
%   5. Rotate to posterior (view(0, 0)) → screenshot → "panel b" / "panel d".
%
% Coordinates come from a Lead-DBS-format intraop coordinate table (set the
% path in mni_src below).  The expected file contains a PatTable variable
% with mid_mni_{x,y,z} columns populated (the standard PatTable_intraop.mat
% in reference_data has those columns all zero).  Out of 361 analysis rows,
% 330 join to the coord table on (Patient, Hemisphere, Trajectory,
% Depth_documented); the other 31 are alternate depths along the same
% trajectories and would overlap spatially.  STN-target sites only.
%
% Cohort colour matches main Fig 2 / Suppl. Fig. 3 intraop style:
%   colIntra = [0.20 0.35 0.55]

% Do NOT clearvars / close — we want to preserve the open Lead-DBS scene
% whose axes we are about to target.
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));

%% Load intraop MNI coords from stuff.mat, restricted to STN target
% ← CONFIGURE FOR YOUR SYSTEM: path to a Lead-DBS-format intraop coordinate
%   table (a .mat file with a PatTable variable carrying mid_mni_{x,y,z}).
mni_src = data_paths('intraop_mni_coords');
s = load(mni_src);
T = s.PatTable;

is_stn = string(T.target) == "STN";
mni    = [T.mid_mni_x, T.mid_mni_y, T.mid_mni_z];
has_mni = ~all(mni == 0, 2) & ~any(isnan(mni), 2);

keep = is_stn & has_mni;
X = mni(keep, :);
fprintf('Intraop stim sites plotted: %d (STN target, non-zero MNI)\n', size(X,1));
fprintf('  Source: %s\n', mni_src);

%% Scatter into the current Lead-DBS axes
colIntra    = [0.20 0.35 0.55];
marker_mm   = 0.3;                     % sphere radius (mm)
marker_alpha = 0.5;

ax = gca;
hold(ax, 'on');

% Hide GPi / GPe / RN, recolour STN to aubergine (matches makeMesoSlice).
prepare_suppfig2_scene(ax);

add_spheres(ax, X, colIntra, marker_mm, marker_alpha, 'Intraop stim sites');

% Sanity check: count patches actually on the axes.
n_on_axes = numel(findobj(ax, 'Type', 'Patch', 'Tag', 'Intraop stim sites'));
status = "OK"; if n_on_axes ~= size(X,1), status = "MISMATCH"; end
fprintf(['Intraop markers on axes: %d / expected %d  [%s]\n' ...
         'Rotate the scene and take two screenshots:\n' ...
         '   dorsal     :  view(0, 90)\n' ...
         '   posterior  :  view(0, 0)\n'], n_on_axes, size(X,1), status);


%% ── helper: sphere-as-patch for each point ────────────────────────────────
function add_spheres(ax, XYZ, col, r, alpha, tag)
[xs, ys, zs] = sphere(20);
xs = xs * r;  ys = ys * r;  zs = zs * r;
for i = 1:size(XYZ,1)
    fvc = surf2patch(xs + XYZ(i,1), ys + XYZ(i,2), zs + XYZ(i,3));
    patch(ax, 'Faces', fvc.faces, 'Vertices', fvc.vertices, ...
          'FaceColor', col, 'FaceAlpha', alpha, 'EdgeAlpha', 0, ...
          'FaceLighting', 'gouraud', ...
          'SpecularStrength', 0.2, 'DiffuseStrength', 0.9, ...
          'AmbientStrength', 0.35, ...
          'Tag', tag);
end
end
