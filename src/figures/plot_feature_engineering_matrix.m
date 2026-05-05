function plot_feature_engineering_matrix(wPAM, yObs, yHat, outFile, opts)
% plot_feature_engineering_matrix
%
% wPAM : [N x 10] segment-wise activation (%) per stimulation setting
% yObs : [N x 1] observed side effects (0/1)
% yHat : [N x 1] predicted probability (0..1)
%
% Rows are shown in the given order (no sampling, no randomization).
% Data should be filtered/sorted BEFORE calling this function.
%
% outFile : '.pdf' or '.png'
%
% opts fields (optional):
%   .vmax  = []      % activation value mapping to max color (default = max(wPAM(:)))
%   .gamma = 0.6     % nonlinear mapping for visualization
%   .bg    = [0.95 0.95 0.95]

if nargin < 5
    opts = struct();
end

if ~isfield(opts,'gamma'), opts.gamma = 0.6; end
if ~isfield(opts,'bg'),    opts.bg    = [0.95 0.95 0.95]; end
if ~isfield(opts,'vmax'),  opts.vmax  = []; end

% --- sanity checks ---
N = size(wPAM,1);
assert(size(wPAM,2) == 10, 'wPAM must be N x 10');
assert(numel(yObs) == N && numel(yHat) == N, 'yObs/yHat size mismatch');

yObs = yObs(:);
yHat = min(max(yHat(:),0),1);

% --- vmax ---
if isempty(opts.vmax)
    vmax = max(wPAM(:));
else
    vmax = opts.vmax;
end
if vmax <= 0, vmax = 1; end

% --- colormaps ---
cmapAct = cmap_activation_apricot(100, opts.bg);
cmapHat = cmap_pred_gray_red(100, opts.bg);

colObsNo  = [0.85 0.85 0.85];
colObsYes = cmapHat(end,:);

% --- layout ---
nFeat = 10;
cellGap = 0.12;
headerH = 0.9;
colW = [ones(1,nFeat), 0.7, 0.7]; % features | Obs | Pred
nCols = numel(colW);

% x positions
xLeft = zeros(1,nCols);
x = 0;
for c = 1:nCols
    xLeft(c) = x;
    x = x + colW(c);
end
totalW = sum(colW);
totalH = headerH + N;

% --- figure ---
f = figure('Color', opts.bg, 'Units','pixels', 'Position',[100 100 1200 900]);
ax = axes('Parent', f);
axis(ax,'off');
hold(ax,'on');

% --- header: segment identity ---
fiber10 = [ ...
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

for k = 1:nFeat
    drawCell(ax, xLeft(k), totalH - headerH, colW(k), headerH, fiber10(k,:), cellGap);
    text(ax, xLeft(k)+colW(k)/2, totalH-headerH/2, num2str(k), ...
        'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
        'FontSize', 11, 'Color', [1 1 1]*0.97);
end

% Obs / Pred headers
text(ax, xLeft(nFeat+1)+colW(nFeat+1)/2, totalH-headerH/2, 'Obs', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontSize', 11, 'Color', [0.25 0.25 0.25]);

text(ax, xLeft(nFeat+2)+colW(nFeat+2)/2, totalH-headerH/2, 'Pred', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontSize', 11, 'Color', [0.25 0.25 0.25]);

% --- matrix ---
for r = 1:N
    yBase = totalH - headerH - r;

    % features
    for k = 1:nFeat
        v = max(0, wPAM(r,k));
        t = min(1, v / vmax);
        t = t ^ opts.gamma;
        idx = 1 + round(t * (size(cmapAct,1)-1));
        drawCell(ax, xLeft(k), yBase, colW(k), 1, cmapAct(idx,:), cellGap);
    end

    % observed
    if yObs(r) >= 0.5
        faceObs = colObsYes;
    else
        faceObs = colObsNo;
    end
    drawCell(ax, xLeft(nFeat+1), yBase, colW(nFeat+1), 1, faceObs, cellGap);

    % predicted
    idxP = 1 + round(yHat(r) * (size(cmapHat,1)-1));
    drawCell(ax, xLeft(nFeat+2), yBase, colW(nFeat+2), 1, cmapHat(idxP,:), cellGap);
end

xlim(ax, [0 totalW]);
ylim(ax, [0 totalH]);

% --- export ---
if nargin >= 4 && ~isempty(outFile)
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



function drawCell(ax, x, y, w, h, face, gap)
% Draw rectangle cell with internal gap, no edge (clean look)
gx = gap * 0.5;
gy = gap * 0.5;
xx = x + gx;
yy = y + gy;
ww = max(0.001, w - gap);
hh = max(0.001, h - gap);

rectangle(ax, 'Position',[xx yy ww hh], ...
    'FaceColor', face, 'EdgeColor','none');
end

function cmap = cmap_activation_apricot(n, bg)
if nargin < 1, n = 100; end
if nargin < 2, bg = [0.95 0.95 0.95]; end
hex = { ...
    '#efe6dc' ...
    '#e7d2bf' ...
    '#d9b192' ...
    '#c98963' ...
    '#a85e3d' ...
    '#6f2f22' ...
    };
A  = hex2rgb_mat(hex);
xA = linspace(0,1,size(A,1));
x  = linspace(0,1,n);
cmap = interp1(xA, A, x, 'pchip');
cmap = min(max(cmap,0),1);
% keep 0% distinguishable from bg
if norm(cmap(1,:) - bg) < 0.04
    cmap(1,:) = max(0, bg - 0.06);
end
end

function cmap = cmap_pred_gray_red(n, bg)
% Predicted side-effect probability: light gray -> dark muted red
if nargin < 1, n = 100; end
if nargin < 2, bg = [0.95 0.95 0.95]; end

hex = { ...
    '#d7d7d7' ... % 0
    '#c9c9c9' ...
    '#b88a84' ...
    '#9a4b4b' ...
    '#7a1f1f' ... % 1
    };

A  = hex2rgb_mat(hex);
xA = linspace(0,1,size(A,1));
x  = linspace(0,1,n);
cmap = interp1(xA, A, x, 'pchip');
cmap = min(max(cmap,0),1);

% ensure low end still visible on bg
if norm(cmap(1,:) - bg) < 0.04
    cmap(1,:) = max(0, bg - 0.10);
end
end

function rgb = hex2rgb_mat(hexcell)
rgb = zeros(numel(hexcell),3);
for i = 1:numel(hexcell)
    h = char(hexcell{i}); h(h=='#') = [];
    rgb(i,:) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end