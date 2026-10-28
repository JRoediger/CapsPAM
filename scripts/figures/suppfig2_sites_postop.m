% suppfig2_sites_postop.m
%
% Add postoperative DBS-contact MNI coordinates to an already-open Lead-DBS
% scene, as orange spheres (cohort colour).  Each dot sits at the CENTRE
% OF THE OUTER CYLINDER SURFACE of each SenSight directional contact
% (indices 2–7); ring contacts (1 tip, 8 top) sit on the lead axis.
%
%   1. Open Lead-DBS → Run (without selecting a patient) → MNI scene.
%   2. Adjust the atlas / lighting to taste.
%   3. Run this script from the repo root.
%   4. Rotate and take two screenshots:
%         dorsal     :  view(0, 90)
%         posterior  :  view(0, 0)
%
% Reconstructions come from a Lead-DBS v3 BIDS layout (set bids_root below):
%     <bids_root>/sub-<id>/reconstruction/sub-<id>_desc-reconstruction.mat
% which contains the full 8-contact directional split AND reco.mni.coords_mm.
% Pre-directional flat ea_reconstruction.mat layouts are NOT supported.
%
% Cohort colour matches main Fig 2 / Suppl. Fig. 3 postop style:
%   colPost = [0.75 0.45 0.15]

% Do NOT clearvars / close — we want to preserve the open Lead-DBS scene
% whose axes we are about to target.
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));

%% Postop cohort (same list as supp_table2 / supp_dysarthria)
% ← CONFIGURE FOR YOUR SYSTEM: Lead-DBS v3 BIDS root containing per-patient
%   reconstructions at <bids_root>/sub-<id>/reconstruction/sub-<id>_desc-reconstruction.mat
bids_root = data_paths('bids_root');
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
patients  = get_postop_cohort_patients(fullfile(DATA_ROOT, 'KB_processed', 'PAM'));
fprintf('Postop cohort: %d patients.\n', numel(patients));

%% Collect surface-centre contact coordinates
all_XYZ = zeros(0, 3);
for i = 1:numel(patients)
    p = patients(i);
    recof = fullfile(bids_root, "sub-"+p, "reconstruction", ...
                     "sub-"+p+"_desc-reconstruction.mat");
    if ~isfile(recof)
        warning('supp_fig6: reconstruction missing for %s', p); continue
    end
    r = load(recof); reco = r.reco;
    if ~isfield(reco,'mni') || ~isfield(reco.mni,'coords_mm')
        warning('supp_fig6: no reco.mni for %s', p); continue
    end

    surf = sensight_surface_centres(reco.mni);   % {1×2} [8×3] each
    for side = 1:2
        if ~isempty(surf{side})
            all_XYZ = [all_XYZ; surf{side}]; %#ok<AGROW>
        end
    end
end
fprintf('Total postop contacts: %d\n', size(all_XYZ,1));

%% Scatter into current Lead-DBS axes
colPost      = [0.75 0.45 0.15];
marker_mm    = 0.3;
marker_alpha = 0.5;

ax = gca;
hold(ax, 'on');

% Hide GPi / GPe / RN, recolour STN to aubergine (matches makeMesoSlice).
prepare_suppfig2_scene(ax);

add_spheres(ax, all_XYZ, colPost, marker_mm, marker_alpha, 'Postop contacts');

% Sanity check: count patches actually on the axes.
n_on_axes = numel(findobj(ax, 'Type', 'Patch', 'Tag', 'Postop contacts'));
status = "OK"; if n_on_axes ~= size(all_XYZ,1), status = "MISMATCH"; end
fprintf(['Postop markers on axes: %d / expected %d  [%s]\n' ...
         '   dorsal     :  view(0, 90)\n' ...
         '   posterior  :  view(0, 0)\n'], n_on_axes, size(all_XYZ,1), status);


%% ── helper ───────────────────────────────────────────────────────────────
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
