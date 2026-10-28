function ax2 = makeMesoSlice(im, zPlane, xLim, yLim, opts)
% makeMesoSlice  Create a NEW 2D meso slice figure from a 3D scene.
%
% ax2 = makeMesoSlice(im, zPlane, xLim, yLim)
%
% - Intersects Patch meshes (Faces/Vertices) with plane Z=zPlane
% - STN + electrode (Contacts/Insulation) are FILLED by rasterizing contours
%   and using imfill + bwboundaries (robust to gaps/duplicates/ordering)
% - Fibers (CSTd_*) are plotted as UPSAMPLED POINTS (x100..x1000) with
%   STRONG jitter to avoid clustering, while rejecting points that would
%   fall inside STN/contacts/insulation (exclusion mask).
%
% REQUIREMENT: Image Processing Toolbox (imfill, bwboundaries, imdilate, imclose, strel)

bg = [0.95 0.95 0.95];
if nargin < 5 || isempty(opts), opts = struct(); end
% opts.ActiveContactTag : Tag (or cellstr of Tags) of the active contact patch(es),
%                         drawn last in opts.ActiveColor (default dark apricot)
% opts.ActiveColor      : 1x3 RGB (default [0.66 0.37 0.24])
% opts.ActiveEdgeColor  : 1x3 RGB (default [0.10 0.10 0.10])
% opts.NoColorbar       : true to skip the discrete segment colorbar
if ~isfield(opts,'ActiveContactTag'), opts.ActiveContactTag = {}; end
if ~isfield(opts,'ActiveColor'),      opts.ActiveColor = [0.66 0.37 0.24]; end
if ~isfield(opts,'ActiveEdgeColor'),  opts.ActiveEdgeColor = [0.10 0.10 0.10]; end
if ~isfield(opts,'NoColorbar'),       opts.NoColorbar = false; end
if ischar(opts.ActiveContactTag) || isstring(opts.ActiveContactTag), opts.ActiveContactTag = cellstr(opts.ActiveContactTag); end

% -------------------- Resolve source axes --------------------
if isa(im,'matlab.graphics.axis.Axes')
    srcAx = im;
elseif isa(im,'matlab.ui.Figure')
    srcAx = get(im,'CurrentAxes');
    if isempty(srcAx), error('makeMesoSlice:NoAxes','No current axes in figure.'); end
else
    error('makeMesoSlice:BadInput','im must be an Axes or Figure handle.');
end

% -------------------- Collect patches ------------------------
Patches = findobj(srcAx,'Type','Patch');
if isempty(Patches), error('makeMesoSlice:NoPatches','No Patch objects found.'); end

% Robust names: DisplayName -> Tag -> ""
names = strings(numel(Patches),1);
for i = 1:numel(Patches)
    dn = string(Patches(i).DisplayName);
    tg = string(Patches(i).Tag);
    if dn ~= ""
        names(i) = dn;
    elseif tg ~= ""
        names(i) = tg;
    else
        names(i) = "";
    end
end

% -------------------- Group selection ------------------------
isFiber      = startsWith(names,"CSTd_");
isSTN        = (names=="STN_left") | (names=="STN_right");
isContact    = contains(names,"_Contact",'IgnoreCase',true);
isInsulation = contains(names,"_Insulation",'IgnoreCase',true);

fiberPatches      = Patches(isFiber);
stnPatches        = Patches(isSTN);
contactPatches    = Patches(isContact);
insulationPatches = Patches(isInsulation);

% -------------------- New figure / axes ----------------------
fig2 = figure('Color', bg, 'Name', sprintf('Meso slice Z=%.3f', zPlane));
ax2  = axes(fig2, 'Color', bg);
hold(ax2,'on'); axis(ax2,'equal'); axis(ax2,'off');
set(ax2,'XLim',xLim,'YLim',yLim,'YDir','normal');

% -------------------- Styles --------------------------------
aubergine = [0.45 0.20 0.40];
colIns    = [0.85 0.85 0.85];
colCon    = [0.45 0.45 0.45];

stSTN = struct('FaceColor',aubergine,'FaceAlpha',0.18,'EdgeColor',aubergine,'LineWidth',0.5, ...
    'Res',1600,'LinePix',3,'CloseRadius',7,'MaxRegions',3);
stIns = struct('FaceColor',colIns,'FaceAlpha',1,'EdgeColor',[0.10 0.10 0.10],'LineWidth',0.5, ...
    'Res',1600,'LinePix',2,'CloseRadius',5,'MaxRegions',5);
stCon = struct('FaceColor',colCon,'FaceAlpha',1,'EdgeColor',[0.10 0.10 0.10],'LineWidth',0.5, ...
    'Res',1600,'LinePix',2,'CloseRadius',4,'MaxRegions',20);

% -------------------- Filled objects (draw) -------------------
[xSTN,ySTN] = collectGroupContours(stnPatches, zPlane, xLim, yLim);
fillFromContourRaster(ax2, xSTN, ySTN, xLim, yLim, stSTN);

[xI,yI] = collectGroupContours(insulationPatches, zPlane, xLim, yLim);
fillFromContourRaster(ax2, xI, yI, xLim, yLim, stIns);

[xC,yC] = collectGroupContours(contactPatches, zPlane, xLim, yLim);
fillFromContourRaster(ax2, xC, yC, xLim, yLim, stCon);

% Active contact(s): drawn on top in a highlight colour
if ~isempty(opts.ActiveContactTag)
    isAct = ismember(string(arrayfun(@(p) string(p.Tag), Patches)), string(opts.ActiveContactTag));
    if any(isAct)
        stAct = stCon; stAct.FaceColor = opts.ActiveColor; stAct.EdgeColor = opts.ActiveEdgeColor;
        [xCa,yCa] = collectGroupContours(Patches(isAct), zPlane, xLim, yLim);
        if isempty(xCa), warning('makeMesoSlice:ActiveNotCut', 'Active contact %s is not cut by z = %.2f.', strjoin(opts.ActiveContactTag, ','), zPlane); end
        fillFromContourRaster(ax2, xCa, yCa, xLim, yLim, stAct);
    else
        warning('makeMesoSlice:ActiveNotFound', 'No patch with Tag %s.', strjoin(opts.ActiveContactTag, ','));
    end
end


% -------------------- Exclusion mask (STN + electrode) --------
% Build in the same raster width so mapping is consistent.
Wmask = stSTN.Res;
BW_STN = contourToMask(xSTN, ySTN, xLim, yLim, Wmask, stSTN.LinePix, stSTN.CloseRadius);
BW_INS = contourToMask(xI,   yI,   xLim, yLim, Wmask, stIns.LinePix, stIns.CloseRadius);
BW_CON = contourToMask(xC,   yC,   xLim, yLim, Wmask, stCon.LinePix, stCon.CloseRadius);
BW_excl = BW_STN | BW_INS | BW_CON;

% -------------------- Fibers as upsampled POINTS --------------
fiberUpsampleFactor = 2;    % 100..1000
fiberMarkerSize     = 4;
fiberAlpha          = 1;
fiberjitter         = 20;

plotFiberPointsUpsampled(ax2, fiberPatches, zPlane, xLim, yLim, ...
    fiberUpsampleFactor, fiberMarkerSize, fiberAlpha, ...
    BW_excl, Wmask, fiberjitter);

% -------------------- Scale bar -------------------------------
addScaleBar2D(ax2, 2, 'Location',"SW", 'Color',[0.1 0.1 0.1], 'LineWidth',1.5, 'FontSize',12);

if ~opts.NoColorbar, addDiscreteSegmentColorbar(ax2, srcAx, names, Patches); end

% =====================================================================
% Helpers (nested for single-file portability)
% =====================================================================

    function plotFiberPointsUpsampled(ax, patchHandles, zPl, xL, yL, factor, mSize, mAlpha, BWex, W, jitter_sigma)
        useExcl = ~isempty(BWex);
        if useExcl
            H = size(BWex,1);
            toPix = @(x,y) deal( ...
                round( 1 + (x - xL(1)) / (xL(2)-xL(1)) * (W-1) ), ...
                round( 1 + (yL(2) - y) / (yL(2)-yL(1)) * (H-1) ) );
        end

        % ---- Preallocate buffers (grow in chunks) ----
        chunk = 2e5;
        X = nan(chunk,1);
        Y = nan(chunk,1);
        C = nan(chunk,3);
        n = 0;

        for ph = patchHandles(:)'
            [xx,yy] = slicePatchToZPlaneXY(ph, zPl, xL, yL, 'any');
            if isempty(xx), continue; end
            m = ~isnan(xx) & ~isnan(yy);
            x0 = xx(m); y0 = yy(m);
            if numel(x0) < 30, continue; end

            % Upsample + jitter
            [xu,yu] = upsamplePointCloud2D(x0, y0, factor, jitter_sigma);

            % Clip to view
            in = xu>=xL(1) & xu<=xL(2) & yu>=yL(1) & yu<=yL(2);
            xu = xu(in); yu = yu(in);
            if isempty(xu), continue; end

            % Reject points inside STN/electrode
            if useExcl
                [cc, rr] = toPix(xu, yu);
                cc = min(max(cc,1),W);
                rr = min(max(rr,1),H);
                bad = BWex(sub2ind([H,W], rr, cc));
                xu = xu(~bad); yu = yu(~bad);
                if isempty(xu), continue; end
            end

            col = ph.FaceColor;
            if ischar(col) || isstring(col)
                col = [0.5 0.5 0.5];
            end
            col = double(col(:).');

            k = numel(xu);

            % grow buffers if needed
            if n + k > numel(X)
                X = [X; nan(chunk,1)]; %#ok<AGROW>
                Y = [Y; nan(chunk,1)]; %#ok<AGROW>
                C = [C; nan(chunk,3)]; %#ok<AGROW>
            end

            idx = (n+1):(n+k);
            X(idx) = xu;
            Y(idx) = yu;
            C(idx,:) = repmat(col, k, 1);
            n = n + k;
            p = randperm(n);
            
            X=X(p); Y=Y(p); C=C(p,:);

        end

        if n == 0, return; end
        X = X(1:n); Y = Y(1:n); C = C(1:n,:);

        sc = scatter(ax, X, Y, mSize, C, 'filled', 'MarkerEdgeColor','none');
        try
            sc.MarkerFaceAlpha = mAlpha;
        catch
        end
    end


    function [xAll,yAll] = collectGroupContours(patchHandles, zPl, xL, yL)
        xAll = []; yAll = [];
        for ph = patchHandles(:)'
            [xx,yy] = slicePatchToZPlaneXY(ph, zPl, xL, yL, 'any');
            if isempty(xx), continue; end
            xAll = [xAll; xx; nan]; %#ok<AGROW>
            yAll = [yAll; yy; nan]; %#ok<AGROW>
        end
    end

    function [xUp, yUp] = upsamplePointCloud2D(x, y, factor, jitter_sigma)
        x = x(:); y = y(:);
        n = numel(x);
        if n < 10, xUp=x; yUp=y; return; end

        Nnew = max(n, round(n * factor));
        idx = randi(n, Nnew, 1);
        xUp = x(idx); yUp = y(idx);

        % Estimate typical NN distance
        m = min(n, 3000);
        sub = randperm(n, m);
        X = [x(sub) y(sub)];
        D = pdist2(X, X);
        D(D==0) = inf;
        nn = min(D, [], 2);
        s = median(nn(isfinite(nn)));
        if isempty(s) || ~isfinite(s), s = 0.02; end
        sigma = jitter_sigma * s;

        xUp = xUp + sigma * randn(Nnew,1);
        yUp = yUp + sigma * randn(Nnew,1);
    end

    function BW = contourToMask(xLine, yLine, xL, yL, W, linePix, closeRad)
        m = ~isnan(xLine) & ~isnan(yLine);
        H = round(W * (diff(yL)/diff(xL)));
        H = max(H, 200);

        BW = false(H,W);
        if nnz(m) < 10, return; end

        toPix = @(x,y) deal( ...
            round( 1 + (x - xL(1)) / (xL(2)-xL(1)) * (W-1) ), ...
            round( 1 + (yL(2) - y) / (yL(2)-yL(1)) * (H-1) ) );

        nanIdx = find(~m);
        breaks = [0; nanIdx; numel(xLine)+1];

        for b = 1:numel(breaks)-1
            i1 = breaks(b)+1;
            i2 = breaks(b+1)-1;
            if i2-i1 < 1, continue; end

            xs = xLine(i1:i2);
            ys = yLine(i1:i2);

            for k = 1:numel(xs)-1
                xA=xs(k); yA=ys(k);
                xB=xs(k+1); yB=ys(k+1);
                if any(isnan([xA,yA,xB,yB])), continue; end

                pixSizeX = diff(xL)/(W-1);
                nS = max(2, ceil(hypot(xB-xA, yB-yA) / pixSizeX * 0.6));
                xt = linspace(xA,xB,nS);
                yt = linspace(yA,yB,nS);

                [cc, rr] = toPix(xt,yt);
                cc = min(max(cc,1),W);
                rr = min(max(rr,1),H);
                BW(sub2ind([H,W], rr, cc)) = true;
            end
        end

        if linePix > 0
            BW = imdilate(BW, strel('disk', linePix, 0));
        end
        if closeRad > 0
            BW = imclose(BW, strel('disk', closeRad, 0));
        end

        BW = imfill(BW,'holes');
    end

    function fillFromContourRaster(ax, xLine, yLine, xL, yL, st)
        if nargin < 6, st = struct(); end
        st = setDefaults(st);

        m = ~isnan(xLine) & ~isnan(yLine);
        if nnz(m) < 10, return; end

        W = st.Res;
        H = round(W * (diff(yL)/diff(xL)));
        H = max(H, 200);

        BW = false(H,W);

        toPix = @(x,y) deal( ...
            round( 1 + (x - xL(1)) / (xL(2)-xL(1)) * (W-1) ), ...
            round( 1 + (yL(2) - y) / (yL(2)-yL(1)) * (H-1) ) );

        nanIdx = find(~m);
        breaks = [0; nanIdx; numel(xLine)+1];

        for b = 1:numel(breaks)-1
            i1 = breaks(b)+1;
            i2 = breaks(b+1)-1;
            if i2-i1 < 1, continue; end

            xs = xLine(i1:i2);
            ys = yLine(i1:i2);

            for k = 1:numel(xs)-1
                xA=xs(k); yA=ys(k);
                xB=xs(k+1); yB=ys(k+1);
                if any(isnan([xA,yA,xB,yB])), continue; end

                pixSizeX = diff(xL)/(W-1);
                nS = max(2, ceil(hypot(xB-xA, yB-yA) / pixSizeX * 0.6));
                xt = linspace(xA,xB,nS);
                yt = linspace(yA,yB,nS);

                [cc, rr] = toPix(xt,yt);
                cc = min(max(cc,1),W);
                rr = min(max(rr,1),H);
                BW(sub2ind([H,W], rr, cc)) = true;
            end
        end

        if st.LinePix > 0
            BW = imdilate(BW, strel('disk', st.LinePix, 0));
        end
        if st.CloseRadius > 0
            BW = imclose(BW, strel('disk', st.CloseRadius, 0));
        end

        BW = imfill(BW,'holes');

        B = bwboundaries(BW, 'noholes');
        if isempty(B), return; end

        areas = cellfun(@(bb) polyarea(bb(:,2), bb(:,1)), B);
        [~,ord] = sort(areas,'descend');

        nPlot = min(numel(ord), st.MaxRegions);
        for ii = 1:nPlot
            bb = B{ord(ii)};
            if size(bb,1) < 10, continue; end

            rr = bb(:,1); cc = bb(:,2);
            xw = xL(1) + (cc-1)/(W-1) * (xL(2)-xL(1));
            yw = yL(2) - (rr-1)/(H-1) * (yL(2)-yL(1));

            patch(ax, xw, yw, st.FaceColor, ...
                'FaceAlpha', st.FaceAlpha, ...
                'EdgeColor', st.EdgeColor, ...
                'LineWidth', st.LineWidth);
        end
    end

    function st = setDefaults(st)
        if ~isfield(st,'FaceColor'),   st.FaceColor = [0 0 0]; end
        if ~isfield(st,'FaceAlpha'),   st.FaceAlpha = 0.2; end
        if ~isfield(st,'EdgeColor'),   st.EdgeColor = st.FaceColor; end
        if ~isfield(st,'LineWidth'),   st.LineWidth = 1.5; end
        if ~isfield(st,'Res'),         st.Res = 1200; end
        if ~isfield(st,'LinePix'),     st.LinePix = 2; end
        if ~isfield(st,'CloseRadius'), st.CloseRadius = 4; end
        if ~isfield(st,'MaxRegions'),  st.MaxRegions = 5; end
    end

    function [xout,yout] = slicePatchToZPlaneXY(patchH, zPl, xL, yL, clipMode)
        V = patchH.Vertices;
        F = patchH.Faces;
        if isempty(V) || isempty(F), xout=[]; yout=[]; return; end

        sd = V(:,3) - zPl;
        sF = sd(F);
        smin = min(sF,[],2); smax = max(sF,[],2);
        crosses = (smin <= 0) & (smax >= 0) & ~(smin==0 & smax==0);
        F = F(crosses,:);
        if isempty(F), xout=[]; yout=[]; return; end

        v1=V(F(:,1),:); v2=V(F(:,2),:); v3=V(F(:,3),:);
        s1=v1(:,3)-zPl; s2=v2(:,3)-zPl; s3=v3(:,3)-zPl;

        [p12,m12]=edgeIntersect(v1,v2,s1,s2);
        [p23,m23]=edgeIntersect(v2,v3,s2,s3);
        [p31,m31]=edgeIntersect(v3,v1,s3,s1);

        P = nan(size(F,1),3,3);
        P(m12,1,:)=p12(m12,:);
        P(m23,2,:)=p23(m23,:);
        P(m31,3,:)=p31(m31,:);

        xmin=xL(1); xmax=xL(2); ymin=yL(1); ymax=yL(2);
        xout=[]; yout=[];

        for i=1:size(P,1)
            pts = squeeze(P(i,:,:));
            pts = pts(~isnan(pts(:,1)),:);
            if size(pts,1) < 2, continue; end
            pts = unique(round(pts,6),'rows','stable');
            if size(pts,1) < 2, continue; end

            a=pts(1,:); b=pts(2,:);
            ina=inBox(a(1),a(2),xmin,xmax,ymin,ymax);
            inb=inBox(b(1),b(2),xmin,xmax,ymin,ymax);

            if strcmpi(clipMode,'both')
                keep = ina && inb;
            else
                keep = ina || inb || segBoxOverlap(a,b,xmin,xmax,ymin,ymax);
            end
            if ~keep, continue; end

            xout=[xout; a(1); b(1); nan]; %#ok<AGROW>
            yout=[yout; a(2); b(2); nan]; %#ok<AGROW>
        end
    end

    function [P, mask] = edgeIntersect(A,B,sa,sb)
        mask = (sa.*sb <= 0) & (sa ~= sb);
        t = sa ./ (sa - sb);
        P = A + (B-A).*t;
    end

    function tf = inBox(x,y,xmin,xmax,ymin,ymax)
        tf = (x>=xmin) && (x<=xmax) && (y>=ymin) && (y<=ymax);
    end

    function hit = segBoxOverlap(a,b,xmin,xmax,ymin,ymax)
        sxmin=min(a(1),b(1)); sxmax=max(a(1),b(1));
        symin=min(a(2),b(2)); symax=max(a(2),b(2));
        hit = ~(sxmax < xmin || sxmin > xmax || symax < ymin || symin > ymax);
    end
end


function addScaleBar2D(ax, lenMM, varargin)
p = inputParser;
addParameter(p,'Location',"SE");
addParameter(p,'PadFrac',0.06);
addParameter(p,'Color',[0.15 0.15 0.15]);
addParameter(p,'LineWidth',3);
addParameter(p,'Label',sprintf('%g mm',lenMM));
addParameter(p,'FontSize',10);
addParameter(p,'TextOffsetFrac',0.02);
parse(p,varargin{:});
o = p.Results;

xl = xlim(ax); yl = ylim(ax);
dx = diff(xl); dy = diff(yl);
padX = o.PadFrac * dx;
padY = o.PadFrac * dy;

loc = upper(string(o.Location));
switch loc
    case "SE"
        x0 = xl(2) - padX - lenMM; y0 = yl(1) + padY;
    case "SW"
        x0 = xl(1) + padX;        y0 = yl(1) + padY;
    case "NE"
        x0 = xl(2) - padX - lenMM; y0 = yl(2) - padY;
    case "NW"
        x0 = xl(1) + padX;        y0 = yl(2) - padY;
    otherwise
        error('Unknown Location. Use "SE","SW","NE","NW".');
end

x1 = x0 + lenMM;

hold(ax,'on');
line(ax, [x0 x1], [y0 y0], 'Color', o.Color, 'LineWidth', o.LineWidth, 'Clipping','on');

tickH = 0.012 * dy;
line(ax, [x0 x0], [y0-tickH y0+tickH], 'Color', o.Color, 'LineWidth', o.LineWidth, 'Clipping','on');
line(ax, [x1 x1], [y0-tickH y0+tickH], 'Color', o.Color, 'LineWidth', o.LineWidth, 'Clipping','on');

yText = y0 + o.TextOffsetFrac * dy;
text(ax, (x0+x1)/2, yText, o.Label, ...
    'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
    'Color', o.Color, 'FontSize', o.FontSize, 'Clipping','on');
end


function cb = addDiscreteSegmentColorbar(ax2, srcAx, names, Patches)
% Adds a DISCRETE 10-bin colorbar for CST segments (1..10).
% Tries to extract the exact colors from the CSTd_* patches in the source axes.
%
% Usage:
%   cb = addDiscreteSegmentColorbar(ax2, srcAx, names, Patches)

% --- Build 10x3 colormap from patch FaceColor (prefer RIGHT, fallback LEFT) ---
segColors = nan(10,3);

for k = 1:10
    % prefer right hemisphere color if available (usually identical anyway)
    idxR = find(names == "CSTd_" + string(k) + "_right", 1, 'first');
    idxL = find(names == "CSTd_" + string(k) + "_left",  1, 'first');

    if ~isempty(idxR)
        c = Patches(idxR).FaceColor;
    elseif ~isempty(idxL)
        c = Patches(idxL).FaceColor;
    else
        c = [0.5 0.5 0.5]; % fallback grey if missing
    end

    if ischar(c) || isstring(c)
        % If someone left FaceColor as 'flat' etc., fall back
        c = [0.5 0.5 0.5];
    end

    segColors(k,:) = double(c(:)).';
end

% If any NaNs remain, replace with grayscale ramp (safety)
if any(~isfinite(segColors(:)))
    segColors = gray(10);
end

% --- Ensure the target axes uses this discrete colormap ---
colormap(ax2, segColors);
caxis(ax2, [0.5 10.5]);

% --- Create a dummy invisible mappable for the colorbar ---
% Using scatter with CData 1..10 ensures bins exist.
hDummy = scatter(ax2, nan(10,1), nan(10,1), 1, (1:10).', 'filled', ...
    'Visible','off');

% --- Create colorbar ---
cb = colorbar(ax2);
cb.Ticks = 1:10;
cb.TickLabels = compose('%d', 1:10);  % or: {'Seg 1',...}
cb.TickLength = 0;
cb.Box = 'off';
cb.FontSize = 12;

% Make the colorbar show discrete blocks (not interpolated look)
cb.Limits = [0.5 10.5];

% Optional: nicer title
cb.Label.String = 'Capsule segment';
cb.Label.FontSize = 15;

% Optional: place (adjust to taste)
cb.Location = 'northoutside';

% Clean-up: keep dummy handle alive (don’t clear it)
end
