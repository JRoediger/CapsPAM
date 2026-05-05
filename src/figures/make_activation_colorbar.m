function make_activation_colorbar(cmap, vmax, outFile, opts)
% make_activation_colorbar
%
% Standalone colorbar for tract activation visualization with optional
% gamma-aware color mapping.
%
% INPUT
%   cmap    : [N x 3] base colormap (e.g. cmap_activation_apricot)
%   vmax    : maximum activation value (e.g. 30)
%   outFile : '.pdf' or '.png' (optional)
%
% OPTS (optional struct)
%   .gamma    = 1.0        % gamma used for visualization (e.g. 0.6)
%   .ticks    = [0 5 10 20 30]
%   .label    = 'Tract activation (%)'
%   .bg       = [0.95 0.95 0.95]
%   .fontSize = 12
%   .barWidth = 0.18       % relative width of colorbar
%
% NOTE
%   Gamma affects color sampling, not tick spacing.
%
% Example:
%   make_activation_colorbar(cmap, 30, 'activation_cb.pdf', struct('gamma',0.6))

if nargin < 4
    opts = struct();
end

% ---------- defaults ----------
if ~isfield(opts,'gamma'),    opts.gamma = 1.0; end
if ~isfield(opts,'ticks'),    opts.ticks = []; end
if ~isfield(opts,'label'),    opts.label = 'Tract activation (%)'; end
if ~isfield(opts,'bg'),       opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'fontSize'), opts.fontSize = 12; end
if ~isfield(opts,'barWidth'), opts.barWidth = 0.18; end

gamma = opts.gamma;

% ---------- construct gamma-aware colormap ----------
nC = size(cmap,1);

% linear parameter space (true data space)
u = linspace(0,1,nC)';

% apply same gamma mapping as in matrix
uGamma = u .^ gamma;

% resample original colormap under gamma distortion
cmapGamma = interp1(u, cmap, uGamma, 'pchip');
cmapGamma = min(max(cmapGamma,0),1);

% ---------- figure ----------
f = figure('Color', opts.bg, 'Units','pixels', 'Position',[200 200 220 420]);
ax = axes('Parent', f);
axis(ax,'off');

% dummy image to anchor colorbar
imagesc(ax, [0 1], [0 vmax], linspace(0, vmax, nC)');
set(ax,'Visible','off');

colormap(ax, cmapGamma);
caxis(ax, [0 vmax]);

% ---------- colorbar ----------
cb = colorbar(ax, 'Location','eastoutside');
cb.Box = 'off';
cb.Color = [0.25 0.25 0.25];
cb.FontSize = opts.fontSize;
cb.LineWidth = 0.75;

% width
cb.Position(3) = opts.barWidth;

% ticks
if ~isempty(opts.ticks)
    cb.Ticks = opts.ticks;
    cb.TickLabels = arrayfun(@num2str, opts.ticks, 'UniformOutput', false);
end

% label
cb.Label.String = opts.label;
cb.Label.FontSize = opts.fontSize + 1;
cb.Label.Color = [0.25 0.25 0.25];

% ---------- export ----------
if nargin >= 3 && ~isempty(outFile)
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
