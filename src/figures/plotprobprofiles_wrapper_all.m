function hFig = plotprobprofiles_wrapper_all(data, overview, opts)
% Plot probability profiles for ALL hemispheres (Code x Side) in one figure.
%
% Assumptions:
% - 22 hemispheres total (11 Codes x 2 sides) but the function works with any count.
% - data.Contact / overview.Contact are categorical and encode contact identity.
% - overview.ClinAny contains the clinical threshold per (Code, Side, Contact).
%
% Usage:
%   opts = struct;
%   opts.Contact = {"1","2","3","4","5","6","7","8"};  % optional; if omitted -> auto per hemisphere
%   opts.YAsPercent = false;
%   opts.ShowThreshLines = true;
%   opts.InterpMethod = 'linear';  % 'linear' or 'pchip'
%   opts.DoExtrap = false;
%   opts.NCols = 4;                % layout columns
%   hFig = plotprobprofiles_wrapper_all(data, overview, opts);

% ---- defaults
if ~isfield(opts,'Contact'),          opts.Contact = {}; end
if ~isfield(opts,'YAsPercent'),        opts.YAsPercent = false; end
if ~isfield(opts,'ShowThreshLines'),   opts.ShowThreshLines = true; end
if ~isfield(opts,'InterpMethod'),      opts.InterpMethod = 'linear'; end
if ~isfield(opts,'DoExtrap'),          opts.DoExtrap = false; end
if ~isfield(opts,'NCols'),             opts.NCols = 4; end


% ---- list hemispheres
hemi = unique(data(:, {'Code','Side'}), 'rows');
nH = height(hemi);

nCols = opts.NCols;
nRows = ceil(nH / nCols);

hFig = figure;
tl = tiledlayout(nRows, nCols, 'TileSpacing','compact', 'Padding','compact');

for k = 1:nH
    ax = nexttile(tl);
    showcase = struct;
    showcase.Code = hemi.Code(k);
    showcase.Side = hemi.Side(k);
    showcase.Contact = opts.Contact; % may be empty -> auto
    showcase.YAsPercent = opts.YAsPercent;
    showcase.ShowThreshLines = opts.ShowThreshLines;
    showcase.InterpMethod = char(opts.InterpMethod);
    showcase.DoExtrap = opts.DoExtrap;

    plotprobprofiles_into_axes(ax, data, overview, showcase);

    title(ax, sprintf('%s | %s', string(showcase.Code), string(showcase.Side)), 'Interpreter','none', 'FontWeight','normal');
end

end


function plotprobprofiles_into_axes(ax, data, overview, showcase)
% Same logic as plotprobprofiles_new, but draws into an existing axes (no figure).

x        = 0.5:0.5:7;
x_interp = 0.5:0.01:7;      % Option A: start at 0.5 to avoid leading NaNs
nSteps   = numel(x);

% ---- filter hemisphere
maskData = (data.Code == showcase.Code) & (data.Side == showcase.Side);
maskOv   = (overview.Code == showcase.Code) & (overview.Side == showcase.Side);

if ~any(maskData)
    text(ax, 0.5, 0.5, 'no data', 'HorizontalAlignment','center');
    axis(ax,'off'); return
end

tblH = data(maskData,:);
ovH  = overview(maskOv,:);

% ---- choose contacts
if isempty(showcase.Contact)
    contacts_tbl = unique(string(tblH.Contact), 'stable');
else
    contacts_tbl = string(showcase.Contact(:));
    contacts_tbl = contacts_tbl(ismember(contacts_tbl, unique(string(tblH.Contact)))); % keep only existing
end

% sort numeric-looking contacts naturally (1..8)
numVal = str2double(contacts_tbl);
if all(~isnan(numVal))
    [~,ord] = sort(numVal);
    contacts_tbl = contacts_tbl(ord);
end

n = numel(contacts_tbl);
if n == 0
    text(ax, 0.5, 0.5, 'no matching contacts', 'HorizontalAlignment','center');
    axis(ax,'off'); return
end

% ---- amplitude column if present (recommended)
ampCandidates = ["Amp","Amplitude","stimAmp","StimAmp","amplitude_mA","amp_mA","I"];
ampVar = "";
for v = ampCandidates
    if ismember(v, string(tblH.Properties.VariableNames))
        ampVar = v; break
    end
end

% ---- assemble y and CI on protocol grid
y     = nan(nSteps, n);
yhatL = nan(nSteps, n);
yhatU = nan(nSteps, n);

for i = 1:n
    c = contacts_tbl(i);
    ti = tblH(string(tblH.Contact) == c, :);
    if isempty(ti), continue; end

    if ampVar ~= ""
        xi = ti.(ampVar);
        [xi, ord] = sort(xi);
        yi = ti.yhat(ord);
        li = ti.yhatlCI(ord);
        ui = ti.yhatuCI(ord);

        for kk = 1:numel(xi)
            [~, idx] = min(abs(x - xi(kk)));
            y(idx,i)     = yi(kk);
            yhatL(idx,i) = li(kk);
            yhatU(idx,i) = ui(kk);
        end
    else
        m = min(nSteps, height(ti));
        y(1:m,i)     = ti.yhat(1:m);
        yhatL(1:m,i) = ti.yhatlCI(1:m);
        yhatU(1:m,i) = ti.yhatuCI(1:m);
    end
end

lo0 = min(yhatL, yhatU);
hi0 = max(yhatL, yhatU);
yCI = cat(3, lo0, hi0);

% ---- thresholds aligned to contacts
thresh = nan(n,1);
for i = 1:n
    c = contacts_tbl(i);
    oi = ovH(string(ovH.Contact) == c, :);
    if isempty(oi), continue; end
    t = oi.ClinAny;
    t = t(~isnan(t));
    if ~isempty(t), thresh(i) = t(1); end
end

% ---- interpolate on logit scale (NaN-robust)
y_interp   = nan(numel(x_interp), n);
yCI_interp = nan(numel(x_interp), n, 2);

for i = 1:n
    yi = y(:,i); li = yCI(:,i,1); ui = yCI(:,i,2);
    valid = ~(isnan(yi) | isnan(li) | isnan(ui));
    xv = x(valid);
    if numel(xv) < 2, continue; end

    yiL = prob2logit(yi(valid));
    liL = prob2logit(li(valid));
    uiL = prob2logit(ui(valid));

    if showcase.DoExtrap
        yiLi = interp1(xv, yiL, x_interp, showcase.InterpMethod, 'extrap');
        liLi = interp1(xv, liL, x_interp, showcase.InterpMethod, 'extrap');
        uiLi = interp1(xv, uiL, x_interp, showcase.InterpMethod, 'extrap');
        y_interp(:,i)     = logit2prob(yiLi);
        yCI_interp(:,i,1) = logit2prob(liLi);
        yCI_interp(:,i,2) = logit2prob(uiLi);
    else
        inRange = (x_interp >= min(xv)) & (x_interp <= max(xv));

        tmp = nan(size(x_interp)); tmp(inRange) = interp1(xv, yiL, x_interp(inRange), showcase.InterpMethod);
        y_interp(:,i) = logit2prob(tmp);

        tmp = nan(size(x_interp)); tmp(inRange) = interp1(xv, liL, x_interp(inRange), showcase.InterpMethod);
        yCI_interp(:,i,1) = logit2prob(tmp);

        tmp = nan(size(x_interp)); tmp(inRange) = interp1(xv, uiL, x_interp(inRange), showcase.InterpMethod);
        yCI_interp(:,i,2) = logit2prob(tmp);
    end
end

lo = min(yCI_interp(:,:,1), yCI_interp(:,:,2));
hi = max(yCI_interp(:,:,1), yCI_interp(:,:,2));
yCI_interp = cat(3, lo, hi);

% ---- plot into ax
cla(ax); hold(ax,'on');

scale = 1;
ylab = 'p(capsule effects)';
if isfield(showcase,'YAsPercent') && showcase.YAsPercent
    scale = 100;
    ylab = 'p(capsule effects) [%]';
end

% Lines ONCE -> keep handles/colors
ph = plot(ax, x_interp, (scale*y_interp)', 'LineWidth', 1);
lineColors = vertcat(ph.Color);

% Shaded CI with matching colors
for i = 1:n
    loS = scale*yCI_interp(:,i,1);
    hiS = scale*yCI_interp(:,i,2);
    if all(isnan(loS)) || all(isnan(hiS)), continue; end

    fill(ax, [x_interp, fliplr(x_interp)], ...
             [loS', fliplr(hiS')], ...
             lineColors(i,:), 'FaceAlpha', 0.25, 'EdgeColor','none');
end

uistack(ph,'top');

% Threshold markers
probthresh = nan(n,1);
for i = 1:n
    if isnan(thresh(i)) || all(isnan(y_interp(:,i))), continue; end
    [~, idx] = min(abs(x_interp - thresh(i)));
    probthresh(i) = y_interp(idx,i);

    if showcase.ShowThreshLines
        xline(ax, thresh(i), '-', 'Color', lineColors(i,:), 'LineWidth', 1, 'Alpha', 0.25);
    end
end
scatter(ax, thresh, scale*probthresh, 18, lineColors, 'filled');

% Cosmetics: keep compact for tiled plots
xlim(ax, [0.5 7]);
ylim(ax, [0 scale*1.0]);
grid(ax, 'on');
ax.FontSize = 8;
xlabel(ax, 'mA');
ylabel(ax, ylab);

% Optional: only show legend on first tile (comment out if you want none/all)
% if ax.Parent.Children(end) == ax  % not reliable across versions; leave off
% end
% For tiled view, legends get messy; consider disabling:
% legend(ax,'off');

end
