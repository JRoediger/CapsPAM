function H = overlay_vta_region(ax, F, level, opts)
% overlay_vta_region  Fill the |E| >= level region (the 2D cut of the VTA)
% on a meso-slice axes.
%
%   H = overlay_vta_region(ax, F, level, opts)   F from sample_efield_on_plane
%
% opts: .FaceColor (default dark red), .FaceAlpha (0.22), .EdgeColor (= FaceColor),
%       .LineWidth (1.0), .LineStyle ('-'), .excludeMask f(x,y) true -> leave open
%       (not applied to the fill, only kept for API symmetry)

if nargin < 3 || isempty(level), level = 200; end
if nargin < 4, opts = struct(); end
if ~isfield(opts,'FaceColor'), opts.FaceColor = [0.55 0.15 0.15]; end
if ~isfield(opts,'FaceAlpha'), opts.FaceAlpha = 0.22; end
if ~isfield(opts,'EdgeColor'), opts.EdgeColor = opts.FaceColor; end
if ~isfield(opts,'LineWidth'), opts.LineWidth = 1.0; end
if ~isfield(opts,'LineStyle'), opts.LineStyle = '-'; end

hold(ax, 'on');
C = contourc(F.X(1,:), F.Y(:,1), F.mag, [level level]);
H = gobjects(0); i = 1;
while i < size(C, 2)
    n = C(2, i); xy = C(:, i+1:i+n); i = i + n + 1;
    if n < 3, continue; end
    H(end+1) = patch(ax, xy(1,:), xy(2,:), opts.FaceColor, 'FaceAlpha', opts.FaceAlpha, ...
        'EdgeColor', opts.EdgeColor, 'LineWidth', opts.LineWidth, 'LineStyle', opts.LineStyle); %#ok<AGROW>
end
end
