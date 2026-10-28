function make_mapping_slices(coef, act, outDir, prefix, zPlanes, opts)
% make_mapping_slices  Axial meso slices of the ten PLIC segments colour-coded
% by back-projected coefficients (red) and mean fiber activation (blue), as in
% the insets of main Figure 4 and Supplementary Figure 5.
%
%   make_mapping_slices(coef, act, outDir, prefix [, zPlanes [, opts]])
%
%   coef, act  1x10 values for segments I..X (I = anteromedial, X = posterolateral)
%   outDir     output folder; files <prefix>_slice_{coefficients,activation}_z<k>.{png,pdf}
%   zPlanes    axial slice level(s), MNI z in mm (default -6, reproduces the submitted inset)
%   opts       struct with optional fields tractDir, stnFile, tubeR (0.12), tubeN (6),
%              vmaxCoef / vmaxAct (default max of the vector)
%
% Rebuilds the scene without a saved Lead-DBS session: the ten PLIC segment
% tracts (MNI space, left hemisphere) are rendered as tube meshes named
% CSTd_<k>_left, the DISTAL STN as STN_left; colorcode_tracts_activation
% recolours the segments and makeMesoSlice cuts the slice.  The mapping of
% tract file k (CSTdiv<k>) to the manuscript segment is derived from the tract
% centroids at the slice level and printed.  Slice figures are left open.

if nargin < 5 || isempty(zPlanes), zPlanes = -6; end
if nargin < 6, opts = struct(); end
if ~isfield(opts, 'tractDir'), opts.tractDir = 'F:\IC-PAM\OGER_Analyse\Data\AysuTract'; end
if ~isfield(opts, 'stnFile')
    opts.stnFile = fullfile(ea_getearoot, 'templates', 'space', 'MNI152NLin2009bAsym', 'atlases', ...
        'DISTAL Minimal (Ewert 2017)', 'lh', 'STN.nii.gz');
end
if ~isfield(opts, 'tubeR'), opts.tubeR = 0.12; end
if ~isfield(opts, 'tubeN'), opts.tubeN = 6; end
if ~isfield(opts, 'vmaxCoef'), opts.vmaxCoef = max(coef); end
if ~isfield(opts, 'vmaxAct'),  opts.vmaxAct  = max(act);  end
if ~exist(outDir, 'dir'), mkdir(outDir); end
coef = coef(:)'; act = act(:)';
rng(1, 'twister');

for zPlane = zPlanes
    %% scene
    im = figure('Color', 'w', 'Visible', 'off'); ax = axes(im); hold(ax, 'on'); axis(ax, 'equal'); view(ax, 3);
    cen = nan(10, 2);
    for k = 1:10
        S = load(fullfile(opts.tractDir, sprintf('CSTdiv%d.mat', k)));
        [V, F] = fibers_to_tubes(S.fibers, opts.tubeR, opts.tubeN, zPlane);
        patch(ax, 'Faces', F, 'Vertices', V, 'FaceColor', [0.5 0.5 0.5], 'EdgeColor', 'none', ...
            'DisplayName', sprintf('CSTd_%d_left', k));
        near = abs(S.fibers(:, 3) - zPlane) < 0.5; cen(k, :) = mean(S.fibers(near, 1:2), 1);
    end
    % orientation: segment I = anteromedial (largest x and y in the left hemisphere), X = posterolateral
    [~, ordAM] = sort(cen(:, 1) + cen(:, 2), 'descend');
    segOfTract = nan(1, 10); segOfTract(ordAM) = 1:10;
    fprintf('z = %g: segment of tract k (k = 1..10): %s\n', zPlane, mat2str(segOfTract));
    if ~isequal(segOfTract, 10:-1:1) && ~isequal(segOfTract, 1:10)
        warning('Tract order is not monotonic along the anteromedial-posterolateral axis; check the mapping.');
    end

    nii = ea_load_nii(opts.stnFile); img = double(nii.img);
    [fc, vx] = isosurface(permute(img, [2 1 3]), 0.5);    % isosurface x = dim 1 of img, y = dim 2
    vmm = [vx, ones(size(vx, 1), 1)] * nii.mat';          % voxel -> mm (SPM 1-based convention)
    patch(ax, 'Faces', fc, 'Vertices', vmm(:, 1:3), 'FaceColor', [0.45 0.2 0.4], 'EdgeColor', 'none', 'DisplayName', 'STN_left');
    stnXY = vmm(abs(vmm(:, 3) - zPlane) < 0.6, 1:2);

    allXY = [stnXY; cen];
    cx = mean([min(allXY(:, 1)) max(allXY(:, 1))]); cy = mean([min(allXY(:, 2)) max(allXY(:, 2))]);
    half = max(range(allXY(:, 1)), range(allXY(:, 2))) / 2 + 2.5;
    xLim = [cx - half, cx + half]; yLim = [cy - half, cy + half];

    %% panels
    spec = {'coefficients', coef, opts.vmaxCoef, 'red'; 'activation', act, opts.vmaxAct, 'blue'};
    for s = 1:2
        vTract = spec{s, 2}(segOfTract);                    % value of tract k = value of its segment
        colorcode_tracts_activation(ax, vTract, spec{s, 3}, 0, spec{s, 4});
        ax2 = makeMesoSlice(ax, zPlane, xLim, yLim);
        fig2 = ax2.Parent;
        cb = findobj(fig2, 'Type', 'ColorBar');
        if ~isempty(cb)
            cb.TickLabels = cellstr(roman(segOfTract)); cb.Label.String = 'PLIC segment';
        end
        set(fig2, 'Position', [100 100 700 700], 'Color', 'w', 'Name', sprintf('%s slice %s, z = %g', prefix, spec{s, 1}, zPlane));
        set(ax2, 'Color', 'w');
        base = fullfile(outDir, sprintf('%s_slice_%s_z%d', prefix, spec{s, 1}, abs(zPlane)));
        exportgraphics(fig2, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
        exportgraphics(fig2, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
        fprintf('Wrote %s.{png,pdf}\n', base);
    end
    close(im);
end
end

%% ---- local functions ----
function [V, F] = fibers_to_tubes(fib, r, n, zPlane)
% Tube meshes for all fibres of a Lead-DBS fibre matrix (x y z id); only the
% part of each fibre within 4 mm of zPlane is kept (the slice needs no more).
ids = fib(:, 4); V = []; F = []; nv = 0;
theta = linspace(0, 2*pi, n + 1); theta(end) = [];
for id = unique(ids)'
    P = double(fib(ids == id, 1:3));
    keep = abs(P(:, 3) - zPlane) < 4; if nnz(keep) < 2, continue; end
    i1 = find(keep, 1, 'first'); i2 = find(keep, 1, 'last'); P = P(i1:i2, :);
    m = size(P, 1);
    T = gradient(P')'; T = T ./ max(vecnorm(T, 2, 2), 1e-6);
    a = [0 0 1]; if abs(T(1, :) * a') > 0.9, a = [1 0 0]; end
    N1 = cross(T(1, :), a); N1 = N1 / norm(N1);
    ring = zeros(m * n, 3);
    for i = 1:m
        if i > 1, N1 = N1 - (N1 * T(i, :)') * T(i, :); N1 = N1 / max(norm(N1), 1e-6); end   % parallel transport
        N2 = cross(T(i, :), N1);
        ring((i-1)*n + (1:n), :) = P(i, :) + r * (cos(theta') * N1 + sin(theta') * N2);
    end
    [ii, jj] = meshgrid(1:m-1, 1:n);
    a1 = (ii(:)-1)*n + jj(:); a2 = (ii(:)-1)*n + mod(jj(:), n) + 1; b1 = a1 + n; b2 = a2 + n;
    F = [F; nv + [a1 a2 b2; a1 b2 b1]]; %#ok<AGROW>
    V = [V; ring]; nv = nv + m * n;     %#ok<AGROW>
end
end

function s = roman(k)
R = {'I','II','III','IV','V','VI','VII','VIII','IX','X'}; s = string(R(k));
end
