function make_capped_activation_colorbar(cmap, vmaxDisp, vmaxTrue, outFile, opts)
% Horizontal capped colorbar (clean version)
% - Main ramp: 0..vmaxDisp using cmap (optionally gamma-aware sampling)
% - Break: empty gap (NO //, NO separator lines)
% - Saturation block: NEUTRAL GRAY with gray hatch (indicates capped range)
% - Tick at vmaxTrue shown at far right for "true max"
%
% INPUTS
%   cmap     : [Nc x 3] colormap for 0..vmaxDisp
%   vmaxDisp : displayed max before cap (e.g., 30)
%   vmaxTrue : true max (e.g., 100)
%   outFile  : '.pdf' or '.png' (optional)
%   opts     : struct (optional)
%
% OPTS defaults
%   .gamma       = 1.0
%   .bg          = [0.95 0.95 0.95]
%   .ticks       = [0 5 10 20 30]
%   .label       = 'Tract activation (%)'
%   .fontName    = 'Arial'
%   .fontSize    = 12
%   .barHeight   = 0.18
%   .mainFrac    = 0.80
%   .gapFrac     = 0.02
%   .satFrac     = 0.10
%   .satGray     = [0.86 0.86 0.86]
%   .hatchColor  = [0.70 0.70 0.70]
%   .hatchLW     = 0.7
%   .hatchStep   = 0.07
%   .tickLW      = 0.9
%   .tickLen     = 0.035
%   .note        = ''   % e.g. 'Capped at 30% for visualization (true range 0–100%)'

if nargin < 5, opts = struct(); end
if nargin < 4, outFile = ""; end

% defaults
if ~isfield(opts,'gamma'),      opts.gamma = 1.0; end
if ~isfield(opts,'bg'),         opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'ticks'),      opts.ticks = []; end
if ~isfield(opts,'label'),      opts.label = 'Tract activation (%)'; end
if ~isfield(opts,'fontName'),   opts.fontName = 'Arial'; end
if ~isfield(opts,'fontSize'),   opts.fontSize = 12; end
if ~isfield(opts,'barHeight'),  opts.barHeight = 0.18; end
if ~isfield(opts,'mainFrac'),   opts.mainFrac = 0.80; end
if ~isfield(opts,'gapFrac'),    opts.gapFrac  = 0.02; end
if ~isfield(opts,'satFrac'),    opts.satFrac  = 0.10; end
if ~isfield(opts,'satGray'),    opts.satGray  = [0.86 0.86 0.86]; end
if ~isfield(opts,'hatchColor'), opts.hatchColor = [0.70 0.70 0.70]; end
if ~isfield(opts,'hatchLW'),    opts.hatchLW = 0.7; end
if ~isfield(opts,'hatchStep'),  opts.hatchStep = 0.07; end
if ~isfield(opts,'tickLW'),     opts.tickLW = 0.9; end
if ~isfield(opts,'tickLen'),    opts.tickLen = 0.035; end
if ~isfield(opts,'note'),       opts.note = ''; end

assert(vmaxDisp > 0 && vmaxTrue > vmaxDisp, 'Require vmaxTrue > vmaxDisp > 0');

% ----- gamma-aware sampling of colormap -----
Nc = size(cmap,1);
u  = linspace(0,1,Nc)';              % linear
uG = u .^ opts.gamma;                % gamma-distorted sampling
cmapG = interp1(u, cmap, uG, 'pchip');
cmapG = min(max(cmapG,0),1);

% ----- figure/axes -----
f = figure('Color', opts.bg, 'Units','pixels', 'Position',[200 200 900 220]);
ax = axes('Parent', f);
axis(ax,'off'); hold(ax,'on');
xlim(ax,[0 1]); ylim(ax,[0 1]);

% geometry (axes coords)
y0 = 0.48;
h  = opts.barHeight;

xMain0 = 0.08;
xMain1 = xMain0 + opts.mainFrac;
xGap0  = xMain1;
xGap1  = xGap0  + opts.gapFrac;
xSat0  = xGap1;
xSat1  = xSat0  + opts.satFrac;

% ensure fits
if xSat1 > 0.98
    scale = (0.98 - xMain0) / (opts.mainFrac + opts.gapFrac + opts.satFrac);
    xMain1 = xMain0 + opts.mainFrac*scale;
    xGap0  = xMain1;
    xGap1  = xGap0 + opts.gapFrac*scale;
    xSat0  = xGap1;
    xSat1  = xSat0 + opts.satFrac*scale;
end

% ----- main ramp -----
for i = 1:(Nc-1)
    xa = xMain0 + (i-1)/(Nc-1) * (xMain1-xMain0);
    xb = xMain0 + i/(Nc-1)     * (xMain1-xMain0);
    patch(ax, [xa xb xb xa], [y0 y0 y0+h y0+h], cmapG(i,:), 'EdgeColor','none');
end

% ----- neutral saturation block (gray + hatch) -----
patch(ax, [xSat0 xSat1 xSat1 xSat0], [y0 y0 y0+h y0+h], opts.satGray, 'EdgeColor','none');
draw_hatch(ax, xSat0, xSat1, y0, y0+h, opts.hatchStep, opts.hatchColor, opts.hatchLW);

% ----- ticks on main ramp -----
if ~isempty(opts.ticks)
    for t = opts.ticks(:)'
        if t < 0 || t > vmaxDisp, continue; end
        xt = xMain0 + (t / vmaxDisp) * (xMain1 - xMain0);
        plot(ax, [xt xt], [y0-opts.tickLen y0], 'Color',[0.25 0.25 0.25], 'LineWidth',opts.tickLW);
        text(ax, xt, y0-opts.tickLen-0.03, num2str(t), ...
            'HorizontalAlignment','center', 'VerticalAlignment','top', ...
            'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25]);
    end
end

% tick at vmaxDisp (if not already included)
if isempty(opts.ticks) || ~any(abs(opts.ticks - vmaxDisp) < 1e-9)
    xt = xMain1;
    plot(ax, [xt xt], [y0-opts.tickLen y0], 'Color',[0.25 0.25 0.25], 'LineWidth',opts.tickLW);
    text(ax, xt, y0-opts.tickLen-0.03, num2str(vmaxDisp), ...
        'HorizontalAlignment','center', 'VerticalAlignment','top', ...
        'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25]);
end

% ----- tick at vmaxTrue (end of saturation block) -----
xt = xSat1;
plot(ax, [xt xt], [y0-opts.tickLen y0], 'Color',[0.25 0.25 0.25], 'LineWidth',opts.tickLW);
text(ax, xt, y0-opts.tickLen-0.03, num2str(vmaxTrue), ...
    'HorizontalAlignment','center', 'VerticalAlignment','top', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25]);

% label above left
text(ax, xMain0, y0+h+0.09, opts.label, ...
    'HorizontalAlignment','left', 'VerticalAlignment','bottom', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize+1, 'Color',[0.25 0.25 0.25]);

% subtle ">=vmaxDisp" above sat block
text(ax, (xSat0+xSat1)/2, y0+h+0.03, sprintf('\\ge %g', vmaxDisp), ...
    'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize-2, 'Color',[0.35 0.35 0.35]);

% optional note
if ~isempty(opts.note)
    text(ax, xMain0, y0-0.16, opts.note, ...
        'HorizontalAlignment','left', 'VerticalAlignment','top', ...
        'FontName',opts.fontName, 'FontSize',opts.fontSize-2, 'Color',[0.35 0.35 0.35]);
end

% export
if strlength(string(outFile)) > 0
    [~,~,ext] = fileparts(outFile);
    switch lower(ext)
        case '.pdf'
            print(f, outFile, '-dpdf', '-painters');
        case '.png'
            print(f, outFile, '-dpng', '-r600');
        otherwise
            error('Use .pdf or .png for export');
    end
end

end

function draw_hatch(ax, x0, x1, y0, y1, step, col, lw)
% Diagonal hatch lines (45°) clipped to rectangle
bMin = y0 - x1;
bMax = y1 - x0;
bs = bMin:step:bMax;

for b = bs
    pts = [];

    y = x0 + b; if y>=y0 && y<=y1, pts(end+1,:) = [x0 y]; end %#ok<AGROW>
    y = x1 + b; if y>=y0 && y<=y1, pts(end+1,:) = [x1 y]; end %#ok<AGROW>
    x = y0 - b; if x>=x0 && x<=x1, pts(end+1,:) = [x y0]; end %#ok<AGROW>
    x = y1 - b; if x>=x0 && x<=x1, pts(end+1,:) = [x y1]; end %#ok<AGROW>

    if size(pts,1) >= 2
        pts = unique(round(pts,6), 'rows');
        if size(pts,1) >= 2
            plot(ax, pts(1:2,1), pts(1:2,2), 'Color', col, 'LineWidth', lw);
        end
    end
end
end
