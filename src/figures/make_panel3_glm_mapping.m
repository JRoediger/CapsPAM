function make_panel3_glm_mapping(outFile, opts)
% make_panel3_glm_mapping
% Creates a crisp, schematic GLM mapping plot:
% - logistic curve (probability 0..100%)
% - binary observed outcomes (y=0/1) as scatter near 0 and 100 with slight jitter
% - small probability colorbar (0..100) matching your yhat colormap
%
% outFile: 'panel3_glm_mapping.pdf' or '.png' (optional)
%
% opts fields (optional):
%   .bg           = [0.95 0.95 0.95]
%   .fontName     = 'Arial'
%   .fontSize     = 12
%   .etaRange     = [-6 6]
%   .nPoints      = 120
%   .curveLW      = 1.6
%   .pointSize    = 18
%   .alpha0       = 0.75
%   .alpha1       = 0.85
%   .colY0        = [0.85 0.85 0.85]
%   .colY1        = [0.45 0.10 0.10]  % will be overridden by cmap end if provided
%   .showColorbar = true
%   .cmapPred     = []               % pass your cmap_pred_gray_red(100,bg) if you want
%   .ticks        = [0 25 50 75 100]
%
% Note: This is schematic, not an evaluation plot.

if nargin < 2, opts = struct(); end
if nargin < 1, outFile = ""; end

if ~isfield(opts,'bg'),        opts.bg = [0.95 0.95 0.95]; end
if ~isfield(opts,'fontName'),  opts.fontName = 'Arial'; end
if ~isfield(opts,'fontSize'),  opts.fontSize = 12; end
if ~isfield(opts,'etaRange'),  opts.etaRange = [-6 6]; end
if ~isfield(opts,'nPoints'),   opts.nPoints = 120; end
if ~isfield(opts,'ptSize'),     opts.ptSize = 18; end
if ~isfield(opts,'alpha0'),    opts.alpha0 = 0.9; end
if ~isfield(opts,'alpha1'),    opts.alpha1 = 0.85; end
if ~isfield(opts,'colY0'),     opts.colY0 = [0.78 0.78 0.78]; end
if ~isfield(opts,'colY1'),     opts.colY1 = [0.45 0.10 0.10]; end
if ~isfield(opts,'showColorbar'), opts.showColorbar = true; end
if ~isfield(opts,'cmapPred'),  opts.cmapPred = []; end
if ~isfield(opts,'ticks'),     opts.ticks = [0 25 50 75 100]; end
if ~isfield(opts,'curveCol'),     opts.curveCol = [0.5 0.5 0.5]; end
if ~isfield(opts,'curveLW'),     opts.curveLW = 2.6; end


bg = opts.bg;

% Colormap for predicted probability (0..100)
if isempty(opts.cmapPred)
    % fallback: simple gray->dark red (in case you didn't pass your cmap)
    cmap = [linspace(0.88,0.45,100)' linspace(0.88,0.10,100)' linspace(0.88,0.10,100)'];
else
    cmap = opts.cmapPred;
end
cmap = min(max(cmap,0),1);
colY1 = cmap(end,:);

% Figure
f = figure('Color', bg, 'Units','pixels', 'Position',[200 200 900 420]);
ax = axes('Parent', f); hold(ax,'on');
set(ax,'FontName',opts.fontName,'FontSize',opts.fontSize);
box(ax,'off'); grid(ax,'off');


% Schematic observed outcomes sampled from Bernoulli(p)
rng(1); % deterministic look
etaS = linspace(opts.etaRange(1), opts.etaRange(2), opts.nPoints)' + 0.25*randn(opts.nPoints,1);
pS   = 1 ./ (1 + exp(-etaS));
y    = rand(opts.nPoints,1) < pS;

% place points near 0 and 100 with small vertical jitter
jit = 3.5; % percent
yPlot = zeros(opts.nPoints,1);
yPlot(~y) = 0  + (rand(sum(~y),1)-0.5)*2*jit;
yPlot(y)  = 100 + (rand(sum(y),1)-0.5)*2*jit;

% scatter y=0
s0 = scatter(ax, etaS(~y), yPlot(~y), opts.ptSize, 'filled', ...
    'MarkerFaceColor', opts.colY0, ...
    'MarkerEdgeColor','none');
s0.MarkerFaceAlpha = opts.alpha0;

% scatter y=1
s1 = scatter(ax, etaS(y), yPlot(y), opts.ptSize, 'filled', ...
    'MarkerFaceColor', opts.colY1, ...
    'MarkerEdgeColor','none');
s1.MarkerFaceAlpha = opts.alpha1;

% Axis labels
xlabel(ax, 'PCA scores)', 'FontSize', opts.fontSize+1);
ylabel(ax, 'P(motor contraction) (%)', 'FontSize', opts.fontSize+1);

xlim(ax, opts.etaRange);
ylim(ax, [-10 110]);

% helpful reference line at 50%
plot(ax, opts.etaRange, [50 50], 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8);

% small annotation
% text(ax, opts.etaRange(1)+0.2, 104, '\hat{y} = 100 \cdot sigmoid(\eta)', ...
%     'FontName',opts.fontName, 'FontSize',opts.fontSize, 'Color',[0.25 0.25 0.25], ...
%     'HorizontalAlignment','left', 'VerticalAlignment','top');

% Probability colorbar (0..100) matching y-hat style
if opts.showColorbar
    colormap(ax, cmap);
    cb = colorbar(ax, 'Location','eastoutside');
    cb.Box = 'off';
    cb.Color = [0.25 0.25 0.25];
    cb.FontName = opts.fontName;
    cb.FontSize = opts.fontSize;
    cb.LineWidth = 0.8;
    cb.Label.String = 'predicted probability (%)';
    cb.Label.FontSize = opts.fontSize+1;
    cb.Label.Color = [0.25 0.25 0.25];

    caxis(ax, [0 100]);
    cb.Ticks = opts.ticks;
end

% Logistic curve
eta = linspace(opts.etaRange(1), opts.etaRange(2), 600);
p   = 1 ./ (1 + exp(-eta));
p100 = 100*p;

plot(ax, eta, p100, 'LineWidth', opts.curveLW, 'Color', opts.curveCol);
set(gca, 'YAxisLocation', 'right');

% text(ax, opts.etaRange(1)+0.2, -8, ...
%     'rug: observed outcomes', ...
%     'FontSize', opts.fontSize-2, ...
%     'Color', [0.5 0.5 0.5], ...
%     'HorizontalAlignment','left');

% Bin edges
% nb = 14;
% edges = linspace(min(etaS), max(etaS), nb+1);
% binMid = 0.5*(edges(1:end-1)+edges(2:end));
% 
% pObs = nan(1,nb);
% nBin = zeros(1,nb);
% 
% for i=1:nb
%     idx = etaS>=edges(i) & etaS<edges(i+1);
%     nBin(i) = sum(idx);
%     if nBin(i)>0
%         pObs(i) = 100*mean(y(idx));
%     end
% end
% 
% % plot binned observed probability
% scatter(ax, binMid, pObs, 30, 'filled', ...
%     'MarkerFaceColor',[0.55 0.55 0.55], 'MarkerEdgeColor','none');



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
