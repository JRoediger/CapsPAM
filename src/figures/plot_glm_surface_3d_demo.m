function plot_glm_surface_3d_demo(outFile, opts)
% 3D schematic logistic regression surface in PCA space
% Axes: X=PC1, Z=PC2, Y=predicted probability (%)
% Plus two "hint arrows" for PC3 and PC4.
%
% This is schematic (uses chosen coefficients), not your real model.

if nargin < 2, opts = struct(); end
if nargin < 1, outFile = ""; end

% ---- defaults ----
if ~isfield(opts,'bg'), opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'fontName'), opts.fontName = 'Arial'; end
if ~isfield(opts,'fontSize'), opts.fontSize = 12; end
if ~isfield(opts,'nGrid'), opts.nGrid = 80; end

% logistic parameters (schematic)
% eta = b0 + b1*PC1 + b2*PC2   (PC3/PC4 not included in surface, only hinted)
if ~isfield(opts,'b0'), opts.b0 = 0.0; end
if ~isfield(opts,'b1'), opts.b1 = 1.0; end
if ~isfield(opts,'b2'), opts.b2 = -0.9; end

% range in PCA units (schematic)
if ~isfield(opts,'xRange'), opts.xRange = [-3 3]; end  % PC1
if ~isfield(opts,'zRange'), opts.zRange = [-3 3]; end  % PC2

% colormap for probability (0..100)
if ~isfield(opts,'cmapPred') || isempty(opts.cmapPred)
    cmapPred = [linspace(0.88,0.45,100)' linspace(0.88,0.10,100)' linspace(0.88,0.10,100)'];
else
    cmapPred = opts.cmapPred;
end
cmapPred = min(max(cmapPred,0),1);

% ---- grid ----
x = linspace(opts.xRange(1), opts.xRange(2), opts.nGrid);
z = linspace(opts.zRange(1), opts.zRange(2), opts.nGrid);
[X,Z] = meshgrid(x,z);

eta  = opts.b0 + opts.b1*X + opts.b2*Z;
P    = 1 ./ (1 + exp(-eta));
Y    = 100 * P; % probability in %

% ---- figure ----
f = figure('Color', opts.bg, 'Units','pixels', 'Position',[200 200 900 650]);
ax = axes('Parent', f); hold(ax,'on');

% surface
s = surf(ax, X, Y, Z, Y); % note: use Y as color too
s.EdgeColor = 'none';
s.FaceAlpha = 0.95;

colormap(ax, cmapPred);
caxis(ax, [0 100]);

% lighting (subtle)
camlight(ax, 'headlight');
lighting(ax, 'gouraud');

% axes styling
set(ax, 'FontName', opts.fontName, 'FontSize', opts.fontSize);
grid(ax, 'off');
box(ax, 'off');

xlabel(ax, 'PC1', 'FontSize', opts.fontSize+1);
ylabel(ax, 'predicted probability \hat{y} (%)', 'FontSize', opts.fontSize+1);
zlabel(ax, 'PC2', 'FontSize', opts.fontSize+1);

xlim(ax, opts.xRange);
ylim(ax, [0 100]);
zlim(ax, opts.zRange);

% view so that X is horizontal, Z is depth, Y vertical
view(ax, [-45 20]);

% ---- add hint arrows for PC3 and PC4 ----
% We draw them near the origin on the "floor" (Y=0 plane).
% Choose a base point slightly offset so it doesn't overlap the axes.
x0 = opts.xRange(1) + 0.15*range(opts.xRange);
z0 = opts.zRange(1) + 0.15*range(opts.zRange);
y0 = 0;

L  = 0.9;     % arrow length in PCA units
yLift = 0;    % keep on floor

% PC3 arrow: diagonal direction on floor
quiver3(ax, x0, y0+yLift, z0,  0.7*L, 0, 0.2*L, ...
    'Color',[0.35 0.35 0.35], 'LineWidth',1.2, 'MaxHeadSize',0.6);

text(ax, x0+0.7*L*1.05, y0+1.5, z0+0.2*L*1.05, 'PC3', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.35 0.35 0.35]);

% PC4 arrow: different direction on floor
quiver3(ax, x0, y0+yLift, z0,  0.2*L, 0, 0.7*L, ...
    'Color',[0.35 0.35 0.35], 'LineWidth',1.2, 'MaxHeadSize',0.6);

text(ax, x0+0.2*L*1.05, y0+1.5, z0+0.7*L*1.05, 'PC4', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.35 0.35 0.35]);

% ---- optional: colorbar ----
cb = colorbar(ax, 'Location', 'eastoutside');
cb.Box = 'off';
cb.Color = [0.25 0.25 0.25];
cb.FontName = opts.fontName;
cb.FontSize = opts.fontSize;
cb.LineWidth = 0.8;
cb.Label.String = '\hat{y} (%)';
cb.Label.FontSize = opts.fontSize+1;
cb.Label.Color = [0.25 0.25 0.25];
cb.Ticks = [0 25 50 75 100];

% ---- export ----
if strlength(string(outFile)) > 0
    [~,~,ext] = fileparts(outFile);
    switch lower(ext)
        case '.pdf'
            print(f, outFile, '-dpdf', '-painters');
        case '.png'
            print(f, outFile, '-dpng', '-r600');
        otherwise
            error('Use .pdf or .png');
    end
end

end
