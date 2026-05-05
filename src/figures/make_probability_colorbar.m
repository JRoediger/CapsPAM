function make_probability_colorbar(cmap, outFile, opts)
% make_probability_colorbar
%
% Standalone horizontal colorbar for side-effect probability.
%
% INPUT
%   cmap    : [N x 3] colormap (e.g. cmap_pred_gray_red(100,bg))
%   outFile : '.pdf' or '.png' (optional)
%
% OPTS (optional struct)
%   .bg        = [0.95 0.95 0.95]
%   .gamma     = 1.0              % optional gamma sampling (usually 1.0)
%   .ticks     = [0 0.25 0.5 0.75 1]
%   .tickFmt   = '%.2g'           % formatting for tick labels
%   .asPercent = false            % if true: ticks shown as 0..100 (%)
%   .label     = 'Side-effect probability'
%   .fontName  = 'Arial'
%   .fontSize  = 12
%   .barHeight = 0.18
%   .x0        = 0.08
%   .x1        = 0.92
%   .tickLW    = 0.9
%   .tickLen   = 0.035
%
% Example:
%   cmap = cmap_pred_gray_red(100,[0.95 0.95 0.95]);
%   opts = struct('ticks',[0 0.5 1],'label','Predicted side-effect probability');
%   make_probability_colorbar(cmap,'prob_cb.pdf',opts);

if nargin < 3, opts = struct(); end
if nargin < 2, outFile = ""; end

% defaults
if ~isfield(opts,'bg'),        opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'gamma'),     opts.gamma = 1.0; end
if ~isfield(opts,'ticks'),     opts.ticks = [0 0.25 0.5 0.75 1]; end
if ~isfield(opts,'tickFmt'),   opts.tickFmt = '%.2g'; end
if ~isfield(opts,'asPercent'), opts.asPercent = false; end
if ~isfield(opts,'label'),     opts.label = 'Side-effect probability'; end
if ~isfield(opts,'fontName'),  opts.fontName = 'Arial'; end
if ~isfield(opts,'fontSize'),  opts.fontSize = 12; end
if ~isfield(opts,'barHeight'), opts.barHeight = 0.18; end
if ~isfield(opts,'x0'),        opts.x0 = 0.08; end
if ~isfield(opts,'x1'),        opts.x1 = 0.92; end
if ~isfield(opts,'tickLW'),    opts.tickLW = 0.9; end
if ~isfield(opts,'tickLen'),   opts.tickLen = 0.035; end

% gamma-aware sampling
Nc = size(cmap,1);
u  = linspace(0,1,Nc)';
uG = u .^ opts.gamma;
cmapG = interp1(u, cmap, uG, 'pchip');
cmapG = min(max(cmapG,0),1);

% figure
f = figure('Color', opts.bg, 'Units','pixels', 'Position',[200 200 900 220]);
ax = axes('Parent', f);
axis(ax,'off'); hold(ax,'on');
xlim(ax,[0 1]); ylim(ax,[0 1]);

y0 = 0.48;
h  = opts.barHeight;
x0 = opts.x0;
x1 = opts.x1;

% draw ramp
for i = 1:(Nc-1)
    xa = x0 + (i-1)/(Nc-1) * (x1-x0);
    xb = x0 + i/(Nc-1)     * (x1-x0);
    patch(ax, [xa xb xb xa], [y0 y0 y0+h y0+h], cmapG(i,:), 'EdgeColor','none');
end

% ticks
for t = opts.ticks(:)'
    if t < 0 || t > 1, continue; end
    xt = x0 + t * (x1-x0);
    plot(ax, [xt xt], [y0-opts.tickLen y0], 'Color',[0.25 0.25 0.25], 'LineWidth',opts.tickLW);

    if opts.asPercent
        lab = sprintf('%.0f', 100*t);
    else
        lab = sprintf(opts.tickFmt, t);
    end

    text(ax, xt, y0-opts.tickLen-0.03, lab, ...
        'HorizontalAlignment','center', 'VerticalAlignment','top', ...
        'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25]);
end

% label
text(ax, x0, y0+h+0.09, opts.label, ...
    'HorizontalAlignment','left', 'VerticalAlignment','bottom', ...
    'FontName',opts.fontName, 'FontSize',opts.fontSize+1, 'Color',[0.25 0.25 0.25]);

% optional percent sign if using percent ticks
if opts.asPercent
    text(ax, x1, y0-opts.tickLen-0.03, '%', ...
        'HorizontalAlignment','left', 'VerticalAlignment','top', ...
        'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25]);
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
