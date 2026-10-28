function H = overlay_efield_quiver(ax, F, opts)
% overlay_efield_quiver  Draw an E-field arrow overlay (and optional
% magnitude isolines) on a 2D meso-slice axes.
%
%   H = overlay_efield_quiver(ax, F, opts)      F from sample_efield_on_plane
%
% opts (all optional):
%   .step        arrow grid step in mm (default 1.0)
%   .mode        'length' (length ~ log magnitude) | 'uniform' (fixed length)
%   .lenMax      max arrow length in mm (default 0.9)
%   .lenMin      min arrow length in mm (default 0.25)
%   .magRange    [lo hi] V/m mapped to [lenMin lenMax] / colour (default [20 1000], log)
%   .minMag      hide arrows below this |E| (default 20 V/m)
%   .maxRadius   hide arrows farther than this from opts.centre (default Inf)
%   .centre      [x y] active-contact centre for maxRadius / sign checks
%   .flip        true: draw -E. The OSS-DBS export stores E pointing away from
%                the active contact, so the default false already draws outward arrows.
%   .fade        true: arrow alpha scales with log magnitude (default false)
%   .alphaMin    alpha at magRange(1) when fading (default 0.25)
%   .colorMode   'single' | 'magnitude'
%   .color       arrow colour for 'single' (default [0.25 0.25 0.25])
%   .cmap        N x 3 colormap for 'magnitude'
%   .lineWidth   (default 0.8)
%   .headLen     arrow-head length as a fraction of arrow length (default 0.4)
%   .headWidth   arrow-head half-width as a fraction of arrow length (default 0.2)
%   .alpha       arrow alpha (default 0.9)
%   .excludeMask function handle m = f(x,y) returning true where arrows are hidden
%   .iso         vector of |E| levels (V/m) for thin isolines (default [])
%   .isoColor    (default [0.3 0.3 0.3]), .isoWidth (default 0.6), .isoStyle ('-')
%   .isoLabels   true to label isolines (default false)

if nargin < 3, opts = struct(); end
d = @(f, v) (isfield(opts, f) && ~isempty(opts.(f))) * 1;
if ~d('step','')        , opts.step = 1.0; end
if ~d('mode','')        , opts.mode = 'length'; end
if ~d('lenMax','')      , opts.lenMax = 0.9; end
if ~d('lenMin','')      , opts.lenMin = 0.25; end
if ~d('magRange','')    , opts.magRange = [20 1000]; end
if ~d('minMag','')      , opts.minMag = 20; end
if ~d('maxRadius','')   , opts.maxRadius = Inf; end
if ~d('centre','')      , opts.centre = [NaN NaN]; end
if ~d('flip','')        , opts.flip = false; end
if ~d('fade','')        , opts.fade = false; end
if ~d('alphaMin','')    , opts.alphaMin = 0.25; end
if ~d('colorMode','')   , opts.colorMode = 'single'; end
if ~d('color','')       , opts.color = [0.25 0.25 0.25]; end
if ~d('cmap','')        , opts.cmap = cmap_pred_gray_red(64, [0.95 0.95 0.95], 0); end
if ~d('lineWidth','')   , opts.lineWidth = 0.8; end
if ~d('headLen','')     , opts.headLen = 0.4; end
if ~d('headWidth','')   , opts.headWidth = 0.2; end
if ~d('alpha','')       , opts.alpha = 0.9; end
if ~d('iso','')         , opts.iso = []; end
if ~d('isoColor','')    , opts.isoColor = [0.3 0.3 0.3]; end
if ~d('isoWidth','')    , opts.isoWidth = 0.6; end
if ~d('isoStyle','')    , opts.isoStyle = '-'; end
if ~d('isoLabels','')   , opts.isoLabels = false; end
if ~d('excludeMask','') , opts.excludeMask = []; end

hold(ax, 'on');
H = struct('arrows', [], 'iso', []);

% ---- isolines on the fine grid ----
if ~isempty(opts.iso)
    lev = opts.iso(:)'; if isscalar(lev), lev = [lev lev]; end   % scalar would mean 'n lines'
    [C, hc] = contour(ax, F.X, F.Y, F.mag, lev, 'LineColor', opts.isoColor, ...
        'LineWidth', opts.isoWidth, 'LineStyle', opts.isoStyle);
    if opts.isoLabels, clabel(C, hc, 'FontSize', 7, 'Color', opts.isoColor, 'LabelSpacing', 400); end
    H.iso = hc;
end

% ---- arrow grid (subsample the fine grid) ----
k = max(1, round(opts.step / F.spacing));
r0 = 1 + floor(mod(size(F.X,1)-1, k)/2); c0 = 1 + floor(mod(size(F.X,2)-1, k)/2);
if all(isfinite(opts.centre))                         % put a grid node on the contact centre
    [~, ic] = min(abs(F.X(1,:) - opts.centre(1))); [~, ir] = min(abs(F.Y(:,1) - opts.centre(2)));
    r0 = 1 + mod(ir-1, k); c0 = 1 + mod(ic-1, k);
end
rows = r0:k:size(F.X,1); cols = c0:k:size(F.X,2);
X = F.X(rows, cols); Y = F.Y(rows, cols);
U = F.Ex(rows, cols); V = F.Ey(rows, cols); M = F.mag(rows, cols);
if opts.flip, U = -U; V = -V; end
inplane = hypot(U, V);
keep = M >= opts.minMag & inplane > 0;
if all(isfinite(opts.centre))
    keep = keep & hypot(X - opts.centre(1), Y - opts.centre(2)) <= opts.maxRadius;
end
if ~isempty(opts.excludeMask), keep = keep & ~opts.excludeMask(X, Y); end
X = X(keep); Y = Y(keep); U = U(keep); V = V(keep); M = M(keep); inplane = inplane(keep);

% ---- length and colour ----
t = (log10(M) - log10(opts.magRange(1))) / (log10(opts.magRange(2)) - log10(opts.magRange(1)));
t = max(0, min(1, t));
switch lower(opts.mode)
    case 'uniform', L = opts.lenMax * ones(size(M));
    otherwise,      L = opts.lenMin + t * (opts.lenMax - opts.lenMin);
end
ux = U ./ inplane; uy = V ./ inplane;             % in-plane unit direction
switch lower(opts.colorMode)
    case 'magnitude'
        idx = 1 + round(t * (size(opts.cmap,1)-1)); col = opts.cmap(idx, :);
    otherwise
        col = repmat(opts.color, numel(M), 1);
end

% ---- draw: shaft (line) + filled head (patch), centred on the grid point ----
n = numel(X); hl = opts.headLen; hw = opts.headWidth;
x0 = X - 0.5*L.*ux; y0 = Y - 0.5*L.*uy;           % tail
x1 = X + 0.5*L.*ux; y1 = Y + 0.5*L.*uy;           % tip
xb = x1 - hl*L.*ux; yb = y1 - hl*L.*uy;           % head base
px = -uy; py = ux;                                % perpendicular
hx = [x1, xb + hw*L.*px, xb - hw*L.*px]'; hy = [y1, yb + hw*L.*py, yb - hw*L.*py]';
sx = [x0, xb, nan(n,1)]'; sy = [y0, yb, nan(n,1)]';
H.arrows = gobjects(0);
if strcmpi(opts.colorMode, 'single') && ~opts.fade
    h1 = plot(ax, sx(:), sy(:), '-', 'Color', [opts.color opts.alpha], 'LineWidth', opts.lineWidth);
    h2 = patch(ax, hx, hy, opts.color, 'EdgeColor', 'none', 'FaceAlpha', opts.alpha);
    H.arrows = [h1; h2];
elseif strcmpi(opts.colorMode, 'single')
    nb = 6; b = min(nb, 1 + floor(t * nb)); H.arrows = gobjects(0);
    for ib = 1:nb
        m = b == ib; if ~any(m), continue; end
        a = opts.alphaMin + ((ib-0.5)/nb) * (opts.alpha - opts.alphaMin);
        sxi = sx(:, m); syi = sy(:, m);
        h1 = plot(ax, sxi(:), syi(:), '-', 'Color', [opts.color a], 'LineWidth', opts.lineWidth);
        h2 = patch(ax, hx(:, m), hy(:, m), opts.color, 'EdgeColor', 'none', 'FaceAlpha', a);
        H.arrows = [H.arrows; h1; h2];
    end
else
    for i = 1:n
        h1 = plot(ax, sx(1:2,i), sy(1:2,i), '-', 'Color', [col(i,:) opts.alpha], 'LineWidth', opts.lineWidth);
        h2 = patch(ax, hx(:,i), hy(:,i), col(i,:), 'EdgeColor', 'none', 'FaceAlpha', opts.alpha);
        H.arrows = [H.arrows; h1; h2];
    end
end
H.n = n; H.opts = opts;
end
