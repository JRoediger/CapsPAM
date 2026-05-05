function h = plotAxonDiameterHistogram(dFiber_um, myelinColor, varargin)
% plotAxonDiameterHistogram
%   Standalone axon-diameter histogram (for use as an inset or external panel).
%
% INPUT
%   dFiber_um   : outer diameter (axon + myelin) [µm]
%   myelinColor : RGB [1x3] or MATLAB color string
%
% OPTIONAL (Name-Value)
%   'Bins'            : number of bins (default 40)
%   'PDF'             : true = probability density (default false)
%   'LogX'            : true = log10 x-axis (default false)
%   'FigSize'         : [w h] in pixels (default [400 280])
%   'ActivationVec'   : 1x9 vector (0..100) activation probability for dFiber 2:10 µm
%   'ActivatedColor'  : RGB [0..1] (default [111 47 34]/255)
%   'InactivatedColor': RGB [0..1] (default [239 230 220]/255)
%
% OUTPUT
%   h.figure, h.axes, h.bar / h.hist

p = inputParser;
p.addRequired('dFiber_um', @(x) isnumeric(x) && isvector(x) && all(x>0));
p.addRequired('myelinColor');

p.addParameter('Bins', 40, @(x) isnumeric(x) && isscalar(x) && x>1);
p.addParameter('PDF', false, @(x) islogical(x) && isscalar(x));
p.addParameter('LogX', false, @(x) islogical(x) && isscalar(x));
p.addParameter('FigSize', [400 280], @(x) isnumeric(x) && numel(x)==2);
p.addParameter('ActivationVec', [], @(x) isempty(x) || (isnumeric(x) && numel(x)==9));
p.addParameter('ActivatedColor',   [156 83 53]/255,   @(x) isnumeric(x) && numel(x)==3);
p.addParameter('InactivatedColor', [180 180 180]/255, @(x) isnumeric(x) && numel(x)==3);

p.parse(dFiber_um, myelinColor, varargin{:});
S = p.Results;

dFiber_um = dFiber_um(:);

% Colors
myelinRGB = colorToRGB(myelinColor);
histRGB   = myelinRGB .* 0.75;

% Figure
h.figure = figure('Color','w', 'Units','pixels', ...
    'Position',[100 100 S.FigSize]);

h.axes = axes('Parent', h.figure);
hold(h.axes,'on');
box(h.axes,'off');

useActivation = ~isempty(S.ActivationVec);

if useActivation
    % --- activation-weighted histogram via bar ---
    actVec  = S.ActivationVec(:)';
    actDiams = 2:10;

    % per-fiber activation probability (same logic as plotCSTCrossSection)
    pAct = interp1(actDiams, actVec, dFiber_um, 'pchip');
    pAct(dFiber_um < actDiams(1))   = actVec(1);
    pAct(dFiber_um > actDiams(end)) = actVec(end);
    pAct = min(max(pAct, 0), 100) / 100;

    % smooth activation probability curve
    xGrid = linspace(0, 10.5, 300);
    pCurve = interp1(actDiams, actVec, xGrid, 'pchip');
    pCurve(xGrid < actDiams(1))   = actVec(1);
    pCurve(xGrid > actDiams(end)) = actVec(end);
    pCurve = min(max(pCurve, 0), 100);

    actRGB = S.ActivatedColor(:)';

    h.lineAct = plot(h.axes, xGrid, pCurve, 'Color', actRGB, 'LineWidth', 2);

    ylabel(h.axes, 'Activation probability (%)');
    h.axes.YLim = [0 100];
    h.axes.YTick = 0:25:100;

else
    % --- original histogram ---
    if S.PDF
        normMode = 'pdf';
        ylabel(h.axes, 'density');
    else
        normMode = 'count';
        ylabel(h.axes, 'count');
    end

    h.hist = histogram(h.axes, dFiber_um, S.Bins, ...
        'Normalization', normMode, ...
        'FaceColor', histRGB, ...
        'EdgeColor', [0 0 0], ...
        'LineWidth', 0.5);
end

if ~useActivation
    h.axes.YAxis.Visible = 'off';
    h.axes.YColor = 'none';
else
    h.axes.YColor = [0 0 0];
end
xlabel(h.axes, 'Axon diameter (\mum)');
h.axes.FontSize = 15;
h.axes.TickDir = 'out';
h.axes.XColor  = [0 0 0];
h.axes.XLim  = [0, 10.5];
h.axes.XTick = 0:2:10;

if S.LogX
    set(h.axes, 'XScale','log');
end

end

% ===== helper =====
function rgb = colorToRGB(c)
if isnumeric(c)
    rgb = c(:)';
    return;
end
if isstring(c), c = char(c); end
switch lower(strtrim(c))
    case {'k','black'},   rgb = [0 0 0];
    case {'w','white'},   rgb = [1 1 1];
    case {'r','red'},     rgb = [1 0 0];
    case {'g','green'},   rgb = [0 1 0];
    case {'b','blue'},    rgb = [0 0 1];
    case {'c','cyan'},    rgb = [0 1 1];
    case {'m','magenta'}, rgb = [1 0 1];
    case {'y','yellow'},  rgb = [1 1 0];
    otherwise
        error('Unknown color.');
end
end