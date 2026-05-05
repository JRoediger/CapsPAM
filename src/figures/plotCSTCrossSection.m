function out = plotCSTCrossSection(dFiber_um, ecsToFiber, myelinColor, varargin)
% plotCSTCrossSection  Schematic histological cross-section (axon + myelin) as a circle packing.
%
% INPUT
%   dFiber_um   : vector of outer diameters (axon + myelin) [µm]
%   ecsToFiber  : ratio A_ECS / A_fiber (fiber = axon + myelin)
%   myelinColor : RGB (1x3) or MATLAB color string
%
% OPTIONAL (Name-Value)
%   'Seed'            : RNG seed (default 1)
%   'gMean'           : mean g-ratio (default 0.70)
%   'gStd'            : g-ratio standard deviation (default 0.04)
%   'gMin'            : minimum g-ratio (default 0.60)
%   'gMax'            : maximum g-ratio (default 0.85)
%   'PackingDensity'  : target packing density for box-size estimation (default 0.82)
%   'MinGapFrac'      : minimum extra gap as fraction of the median outer radius (default auto)
%   'MaxTries'        : placement attempts per axon (default 6000)
%   'RelaxIters'      : relaxation iterations (default 250)
%   'RelaxStep'       : relaxation step size (default 0.15)
%   'ShowBox'         : true/false (default false)
%   'AxesHandle'      : axes handle; otherwise a new figure is created
%   'AxonLighten'     : 0..1; 0 = same as myelin, 1 = white (default 0.55)
%   'ScaleBarUm'      : scale-bar length [µm] (default 10)
%   'ScaleBarWidth'   : line width (default 3)
%   'ScaleBarMargin'  : margin relative to box size (default 0.06)
%   'ScaleBarCapsUm'  : cap length [µm] (default 0.8)
%   'ScaleBarFont'    : FontSize (default 10)
%   'ActivationVec'   : 1x9 vector (0..100) activation probability for dFiber 2:10 µm
%   'ActivatedColor'  : RGB [0..1] for activated fibers (default [156 83 53]/255)
%   'InactivatedColor': RGB [0..1] for inactivated fibers (default [180 180 180]/255)
%
% OUTPUT struct 'out'
%   .centers_xy_um   : Nx2 centers [µm]
%   .rAxon_um        : Nx1 axon radii [µm]
%   .rFiber_um       : Nx1 outer radii (axon + myelin) [µm]
%   .gRatio          : Nx1 sampled g-ratios
%   .boxSize_um      : box side length [µm]
%   .handles         : graphics handles

% ---------- parse ----------
p = inputParser;
p.addRequired('dAxon_um', @(x) isnumeric(x) && isvector(x) && all(x>0));
p.addRequired('ecsToFiber', @(x) isnumeric(x) && isscalar(x) && x>=0);
p.addRequired('myelinColor');

p.addParameter('Seed', 1, @(x) isnumeric(x) && isscalar(x));
p.addParameter('gMean', 0.70, @(x) isnumeric(x) && isscalar(x));
p.addParameter('gStd', 0.04, @(x) isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('gMin', 0.60, @(x) isnumeric(x) && isscalar(x));
p.addParameter('gMax', 0.85, @(x) isnumeric(x) && isscalar(x));
p.addParameter('PackingDensity', 0.82, @(x) isnumeric(x) && isscalar(x) && x>0 && x<=0.91);
p.addParameter('MinGapFrac', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x>=0));
p.addParameter('MaxTries', 6000, @(x) isnumeric(x) && isscalar(x) && x>10);
p.addParameter('RelaxIters', 250, @(x) isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('RelaxStep', 0.15, @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('ShowBox', false, @(x) islogical(x) && isscalar(x));
p.addParameter('AxesHandle', [], @(x) isempty(x) || isgraphics(x,'axes'));

% new: axon lightening + scale bar
p.addParameter('AxonLighten', 0.55, @(x) isnumeric(x) && isscalar(x) && x>=0 && x<=1);
p.addParameter('ScaleBarUm', 20, @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('ScaleBarWidth', 3, @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('ScaleBarMargin', 0.06, @(x) isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('ScaleBarCapsUm', 2, @(x) isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('ScaleBarFont', 30, @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('BackgroundLighten', 0.95, @(x) isnumeric(x) && isscalar(x) && x>=0 && x<=1);

% activation overlay
p.addParameter('ActivationVec', [], @(x) isempty(x) || (isnumeric(x) && numel(x)==9));
p.addParameter('ActivatedColor',   [156 83 53]/255,   @(x) isnumeric(x) && numel(x)==3);
p.addParameter('InactivatedColor', [180 180 180]/255, @(x) isnumeric(x) && numel(x)==3);



p.parse(dFiber_um, ecsToFiber, myelinColor, varargin{:});
S = p.Results;

dFiber_um = dFiber_um(:);
N = numel(dFiber_um);

rng(S.Seed);

% ---------- g-ratio -> outer radius ----------
g = S.gMean + S.gStd.*randn(N,1);
g = min(max(g, S.gMin), S.gMax);

rFiber = 0.5 * dFiber_um;        % outer radius given
rAxon  = g .* rFiber;            % axon radius via g-ratio

% ---------- target box size from areas ----------
A_fiber = sum(pi * rFiber.^2);
A_total = A_fiber * (1 + ecsToFiber);
L = sqrt(A_total / S.PackingDensity); % side length

% ---------- gap (for more homogeneous ECS distribution) ----------
if isempty(S.MinGapFrac)
    gapFrac = 0.02 + 0.10 * min(ecsToFiber, 1.5) / 1.5; % 0.02 .. 0.12
else
    gapFrac = S.MinGapFrac;
end
gap = gapFrac * median(rFiber);

% ---------- Platzierung: largest-first rejection sampling ----------
[~, order] = sort(rFiber, 'descend');
centers = nan(N,2);

placed = 0;
for kk = 1:N
    i = order(kk);
    ri = rFiber(i);

    ok = false;
    for t = 1:S.MaxTries
        x = ri + (L - 2*ri) * rand;
        y = ri + (L - 2*ri) * rand;

        if placed == 0
            ok = true;
        else
            c = centers(order(1:placed),:);
            r = rFiber(order(1:placed));
            dx = c(:,1) - x;
            dy = c(:,2) - y;
            dist2 = dx.^2 + dy.^2;
            minDist = (r + ri + gap).^2;
            ok = all(dist2 >= minDist);
        end

        if ok
            centers(i,:) = [x y];
            placed = placed + 1;
            break;
        end
    end

    if ~ok
        centers(i,:) = [nan nan];
    end
end

% For any unplaced (nan): brute-force retry in a larger box.
nanIdx = find(any(isnan(centers),2));
if ~isempty(nanIdx)
    L = 1.15 * L;
    for idx = nanIdx(:)'
        ri = rFiber(idx);
        ok = false;
        for t = 1:(2*S.MaxTries)
            x = ri + (L - 2*ri) * rand;
            y = ri + (L - 2*ri) * rand;

            c = centers(~any(isnan(centers),2),:);
            r = rFiber(~any(isnan(centers),2));
            if isempty(c)
                ok = true;
            else
                dx = c(:,1) - x; dy = c(:,2) - y;
                dist2 = dx.^2 + dy.^2;
                minDist = (r + ri + gap).^2;
                ok = all(dist2 >= minDist);
            end

            if ok
                centers(idx,:) = [x y];
                break;
            end
        end
        if ~ok
            error('Could not place all axons. Reduce PackingDensity or ecsToFiber, or increase MaxTries.');
        end
    end
end

% ---------- Relaxation: repulsive forces + boundary ----------
if S.RelaxIters > 0
    step0 = S.RelaxStep;
    for it = 1:S.RelaxIters
        step = step0 * (1 - (it-1)/max(1,S.RelaxIters)); % linear decay
        F = zeros(N,2);

        for i = 1:N
            for j = (i+1):N
                dx = centers(i,1) - centers(j,1);
                dy = centers(i,2) - centers(j,2);
                d = hypot(dx,dy) + eps;

                desired = rFiber(i) + rFiber(j) + gap;
                if d < desired
                    push = (desired - d) / desired;
                    ux = dx / d; uy = dy / d;
                    fi = push * [ux uy];
                    F(i,:) = F(i,:) + fi;
                    F(j,:) = F(j,:) - fi;
                end
            end
        end

        for i = 1:N
            ri = rFiber(i);
            x = centers(i,1); y = centers(i,2);

            left   = (ri + gap) - x;
            right  = x - (L - ri - gap);
            bottom = (ri + gap) - y;
            top    = y - (L - ri - gap);

            if left > 0,   F(i,1) = F(i,1) + left/(ri+gap); end
            if right > 0,  F(i,1) = F(i,1) - right/(ri+gap); end
            if bottom > 0, F(i,2) = F(i,2) + bottom/(ri+gap); end
            if top > 0,    F(i,2) = F(i,2) - top/(ri+gap); end
        end

        centers = centers + step * F;
        centers(:,1) = min(max(centers(:,1), rFiber + gap), L - (rFiber + gap));
        centers(:,2) = min(max(centers(:,2), rFiber + gap), L - (rFiber + gap));
    end
end



% axon color = myelinColor lightened towards white
axonColor = colorToRGB(myelinColor);
myelinRGB = axonColor; % will overwrite below after converting myelinColor too
myelinRGB = colorToRGB(myelinColor);
bgRGB = myelinRGB + S.BackgroundLighten * (1 - myelinRGB);
bgRGB = min(max(bgRGB,0),1);
axonRGB   = myelinRGB + S.AxonLighten * (1 - myelinRGB);
axonRGB   = min(max(axonRGB, 0), 1);

% ---------- activation coloring (optional) ----------
useActivation = ~isempty(S.ActivationVec);
if useActivation
    actVec = S.ActivationVec(:)';          % 1x9, values 0-100
    actDiams = 2:10;                        % corresponding fiber diameters [µm]

    % per-fiber activation probability: pchip within [2,10], clamped outside
    pAct = interp1(actDiams, actVec, dFiber_um, 'pchip');
    pAct(dFiber_um < actDiams(1))   = actVec(1);    % 0 below 2 µm
    pAct(dFiber_um > actDiams(end)) = actVec(end);   % 100 above 10 µm
    pAct = min(max(pAct, 0), 100) / 100;   % -> [0,1]

    % stochastic activation per fiber (uses current RNG state)
    isActivated = rand(N,1) < pAct;

    actRGB   = S.ActivatedColor(:)';
    inactRGB = S.InactivatedColor(:)';

    % per-fiber colors: myelin ring = full color, axon = lightened
    fiberMyelinRGB = repmat(inactRGB, N, 1);
    fiberMyelinRGB(isActivated,:) = repmat(actRGB, sum(isActivated), 1);

    fiberAxonRGB = fiberMyelinRGB + S.AxonLighten * (1 - fiberMyelinRGB);
    fiberAxonRGB = min(max(fiberAxonRGB, 0), 1);

    % background from inactivated color
    bgRGB = inactRGB + S.BackgroundLighten * (1 - inactRGB);
    bgRGB = min(max(bgRGB, 0), 1);
end

% ---------- draw ----------
if isempty(S.AxesHandle)
    fig = figure('Color', bgRGB);
    ax = axes('Parent', fig, 'Color', bgRGB);
else
    ax = S.AxesHandle;
    set(ax, 'Color', bgRGB);
end
hold(ax,'on');
axis(ax,'equal');
axis(ax,'off');

hMy = gobjects(N,1);
hAx = gobjects(N,1);

for i = 1:N
    x = centers(i,1); y = centers(i,2);
    rO = rFiber(i);
    rI = rAxon(i);

    if useActivation
        myCol = fiberMyelinRGB(i,:);
        axCol = fiberAxonRGB(i,:);
    else
        myCol = myelinRGB;
        axCol = axonRGB;
    end

    hMy(i) = rectangle(ax, 'Position',[x-rO, y-rO, 2*rO, 2*rO], ...
        'Curvature',[1 1], 'FaceColor', myCol, 'EdgeColor','none');

    hAx(i) = rectangle(ax, 'Position',[x-rI, y-rI, 2*rI, 2*rI], ...
        'Curvature',[1 1], 'FaceColor', axCol, 'EdgeColor','none');
end

if S.ShowBox
    rectangle(ax, 'Position',[0 0 L L], 'EdgeColor',[0.2 0.2 0.2], 'LineStyle',':');
end

xlim(ax,[0 L]); ylim(ax,[0 L]);

% ---------- scale bar (data units are µm) ----------
barLen = S.ScaleBarUm;
margin = S.ScaleBarMargin * L;
barY   = margin;
barX0  = margin;
barX1  = barX0 + barLen;

if barX1 > (L - margin)
    barX0 = max(margin, L - margin - barLen);
    barX1 = barX0 + barLen;
end

cap = S.ScaleBarCapsUm;

hScale = plot(ax, [barX0 barX1], [barY barY], 'k-', 'LineWidth', S.ScaleBarWidth);
hCap1  = plot(ax, [barX0 barX0], [barY-cap barY+cap], 'k-', 'LineWidth', S.ScaleBarWidth);
hCap2  = plot(ax, [barX1 barX1], [barY-cap barY+cap], 'k-', 'LineWidth', S.ScaleBarWidth);

labelStr = sprintf('%g \\mum', barLen);
hScaleText = text(ax, (barX0+barX1)/2, barY + 0.03*L, labelStr, ...
    'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
    'Color','k', 'FontSize', S.ScaleBarFont, 'FontWeight','normal');

% ---------- output ----------
out.centers_xy_um = centers;
out.rAxon_um      = rAxon;
out.rFiber_um     = rFiber;
out.gRatio        = g;
out.boxSize_um    = L;
out.handles.myelin = hMy;
out.handles.axon   = hAx;
out.handles.scale  = [hScale; hCap1; hCap2; hScaleText];
out.params = S;
if useActivation
    out.isActivated = isActivated;
    out.pActivation = pAct;
    % diagnostic: interpolated curve on fine grid
    dQuery = linspace(0, max(dFiber_um)*1.05, 200)';
    pQuery = interp1(actDiams, actVec, dQuery, 'pchip');
    pQuery(dQuery < actDiams(1))   = actVec(1);
    pQuery(dQuery > actDiams(end)) = actVec(end);
    pQuery = min(max(pQuery, 0), 100);
    out.activationCurve = [dQuery, pQuery];  % Nx2: [diameter_um, pAct_percent]
end

end

% ===== helper: accept RGB or MATLAB color char/string and return 1x3 RGB =====
function rgb = colorToRGB(c)
if isnumeric(c)
    validateattributes(c, {'numeric'},{'size',[1 3],'>=',0,'<=',1});
    rgb = c;
    return;
end
if isstring(c), c = char(c); end
validateattributes(c, {'char'},{'nonempty'});
switch lower(strtrim(c))
    case {'y','yellow'},   rgb = [1 1 0];
    case {'m','magenta'},  rgb = [1 0 1];
    case {'c','cyan'},     rgb = [0 1 1];
    case {'r','red'},      rgb = [1 0 0];
    case {'g','green'},    rgb = [0 1 0];
    case {'b','blue'},     rgb = [0 0 1];
    case {'w','white'},    rgb = [1 1 1];
    case {'k','black'},    rgb = [0 0 0];
    otherwise
        error('Unknown color. Use RGB [1x3] or a standard MATLAB color code (r,g,b,k,w,c,m,y).');
end
end