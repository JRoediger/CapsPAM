function make_panel3_pca_schematic(explained4, outFile, opts)
% make_panel3_pca_schematic
% Schematic: segment activation (I..X) -> PCA -> PC1..PC4 with explained variance
%
% explained4 : 1x4 vector with explained variance in percent (e.g. [40 30 15 12])
%              If empty, placeholders are used.
%
% outFile    : optional '.pdf' or '.png'
%
% opts fields (optional):
%   .bg       = [0.95 0.95 0.95]
%   .fontName = 'Arial'
%   .fontSize = 12
%   .fiber10  = 10x3 segment colors (optional)
%   .title    = 'Dimensionality reduction (PCA)'

if nargin < 3, opts = struct(); end
if nargin < 2, outFile = ""; end
if nargin < 1 || isempty(explained4)
    explained4 = [40 30 15 12];
end

if ~isfield(opts,'bg'),        opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'fontName'),  opts.fontName = 'Arial'; end
if ~isfield(opts,'fontSize'),  opts.fontSize = 12; end
if ~isfield(opts,'title'),     opts.title = 'Dimensionality reduction (PCA)'; end
if ~isfield(opts,'fiber10')
    opts.fiber10 = [ ...
        0.15 0.35 0.40
        0.20 0.40 0.45
        0.25 0.45 0.50
        0.30 0.50 0.55
        0.35 0.55 0.60
        0.40 0.60 0.65
        0.50 0.65 0.70
        0.60 0.70 0.75
        0.70 0.75 0.80
        0.80 0.80 0.85 ];
end

bg = opts.bg;

f = figure('Color', bg, 'Units','pixels', 'Position',[220 220 900 260]);
ax = axes('Parent', f); hold(ax,'on');
axis(ax,'off'); xlim(ax,[0 1]); ylim(ax,[0 1]);

fn = opts.fontName;
fs = opts.fontSize;

% Title
text(ax, 0.02, 0.93, opts.title, 'FontName',fn,'FontSize',fs+2, ...
    'Color',[0.25 0.25 0.25], 'HorizontalAlignment','left', 'VerticalAlignment','top');

% Left: mini segment strip (I..X)
x0 = 0.05; y0 = 0.55; w = 0.38; h = 0.18;
segW = w/10;

roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
for k = 1:10
    xa = x0 + (k-1)*segW;
    patch(ax, [xa xa+segW xa+segW xa], [y0 y0 y0+h y0+h], opts.fiber10(k,:), 'EdgeColor','none');
    text(ax, xa+segW/2, y0+h/2, roman{k}, 'FontName',fn,'FontSize',fs-1, ...
        'Color',[1 1 1]*0.97, 'HorizontalAlignment','center', 'VerticalAlignment','middle');
end
text(ax, x0, y0-0.08, 'PLIC segment activation (I–X)', 'FontName',fn,'FontSize',fs, ...
    'Color',[0.25 0.25 0.25], 'HorizontalAlignment','left', 'VerticalAlignment','top');

% Middle: PCA box
bx0 = 0.46; by0 = 0.52; bw = 0.12; bh = 0.22;
patch(ax, [bx0 bx0+bw bx0+bw bx0], [by0 by0 by0+bh by0+bh], bg*0 + 1, ...
    'EdgeColor',[0.35 0.35 0.35], 'LineWidth',1.2);
text(ax, bx0+bw/2, by0+bh*0.63, 'PCA', 'FontName',fn,'FontSize',fs+2, ...
    'Color',[0.2 0.2 0.2], 'HorizontalAlignment','center', 'VerticalAlignment','middle');
text(ax, bx0+bw/2, by0+bh*0.32, 'PC1–PC4', 'FontName',fn,'FontSize',fs, ...
    'Color',[0.25 0.25 0.25], 'HorizontalAlignment','center', 'VerticalAlignment','middle');

% Arrows
plot(ax, [x0+w+0.02 bx0-0.02], [y0+h/2 y0+h/2], 'Color',[0.35 0.35 0.35], 'LineWidth',1.2);
plot(ax, [bx0-0.03 bx0-0.02], [y0+h/2 y0+h/2], 'Color',[0.35 0.35 0.35], 'LineWidth',1.2);

% Right: 4 PC bars
pcx0 = 0.62; pcy0 = 0.52; pcw = 0.33; pch = 0.22;
barW = pcw/4 * 0.75;
gapW = pcw/4 * 0.25;

sum4 = sum(explained4);
for i = 1:4
    xi = pcx0 + (i-1)*(barW+gapW);
    % frame
    patch(ax, [xi xi+barW xi+barW xi], [pcy0 pcy0 pcy0+pch pcy0+pch], ...
        bg*0 + 1, 'EdgeColor',[0.75 0.75 0.75], 'LineWidth',1.0);

    % fill proportional (normalize to max among 4 for visuals)
    frac = explained4(i)/max(explained4);
    patch(ax, [xi xi+barW xi+barW xi], [pcy0 pcy0 pcy0+frac*pch pcy0+frac*pch], ...
        [0.80 0.80 0.82], 'EdgeColor','none');

    text(ax, xi+barW/2, pcy0+pch+0.03, sprintf('PC%d', i), 'FontName',fn,'FontSize',fs, ...
        'Color',[0.25 0.25 0.25], 'HorizontalAlignment','center', 'VerticalAlignment','bottom');

    text(ax, xi+barW/2, pcy0-0.03, sprintf('%.0f%%', explained4(i)), 'FontName',fn,'FontSize',fs-1, ...
        'Color',[0.35 0.35 0.35], 'HorizontalAlignment','center', 'VerticalAlignment','top');
end

text(ax, pcx0, pcy0-0.10, sprintf('Variance explained (PC1–PC4): %.0f%%', sum4), ...
    'FontName',fn,'FontSize',fs, 'Color',[0.25 0.25 0.25], ...
    'HorizontalAlignment','left', 'VerticalAlignment','top');

% Export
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
