function plotprobprofiles(data, overview, showcase)

% -------- defaults
if ~isfield(showcase,'YAsPercent'),      showcase.YAsPercent = false; end
if ~isfield(showcase,'ShowThreshLines'), showcase.ShowThreshLines = true; end
if ~isfield(showcase,'InterpMethod'),    showcase.InterpMethod = 'linear'; end
if ~isfield(showcase,'DoExtrap'),        showcase.DoExtrap = false; end

x        = 0.5:0.5:7;
x_interp = 0.5:0.01:7;
nSteps   = numel(x);

% -------- filter
reqContacts  = string(showcase.Contact(:));
maskData = (data.Code == showcase.Code) & (data.Side == showcase.Side) & ismember(string(data.Contact), reqContacts);
maskOv   = (overview.Code == showcase.Code) & (overview.Side == showcase.Side) & ismember(string(overview.Contact), reqContacts);

tbltmp = data(maskData,:);
ovtmp  = overview(maskOv,:);

if isempty(tbltmp), error('No rows in data after filtering (Code/Side/Contact).'); end
if isempty(ovtmp),  error('No rows in overview after filtering (Code/Side/Contact).'); end

% -------- amplitude column (optional)
ampCandidates = ["Amp","Amplitude","stimAmp","StimAmp","amplitude_mA","amp_mA","I"];
ampVar = "";
for v = ampCandidates
    if ismember(v, string(tbltmp.Properties.VariableNames))
        ampVar = v; break
    end
end
if ampVar == ""
    warning('No amplitude column found. Assuming tbltmp is ordered in 14-step blocks per contact.');
end

% -------- keep requested order
contacts_tbl = reqContacts(:);
n = numel(contacts_tbl);

% -------- build y and CI on protocol grid
y     = nan(nSteps, n);
yhatL = nan(nSteps, n);
yhatU = nan(nSteps, n);

for i = 1:n
    c = contacts_tbl(i);
    ti = tbltmp(string(tbltmp.Contact) == c, :);

    if isempty(ti)
        warning('No data rows for Contact=%s. Skipping.', c);
        continue
    end

    if ampVar ~= ""
        xi = ti.(ampVar);
        [xi, ord] = sort(xi);
        yi = ti.yhat(ord);  li = ti.yhatlCI(ord);  ui = ti.yhatuCI(ord);

        for k = 1:numel(xi)
            [~, idx] = min(abs(x - xi(k))); % snap to protocol step
            y(idx,i)     = yi(k);
            yhatL(idx,i) = li(k);
            yhatU(idx,i) = ui(k);
        end
    else
        m = min(nSteps, height(ti));
        y(1:m,i)     = ti.yhat(1:m);
        yhatL(1:m,i) = ti.yhatlCI(1:m);
        yhatU(1:m,i) = ti.yhatuCI(1:m);
    end
end

% CI sanity
lo0 = min(yhatL, yhatU);
hi0 = max(yhatL, yhatU);
yCI = cat(3, lo0, hi0);

% -------- thresholds aligned to same contact order
thresh = nan(n,1);
for i = 1:n
    c = contacts_tbl(i);
    oi = ovtmp(string(ovtmp.Contact) == c, :);

    if isempty(oi)
        warning('No overview threshold for Contact=%s.', c);
        continue
    end

    t = oi.ClinAny;
    t = t(~isnan(t));
    if isempty(t)
        warning('ClinAny is NaN for Contact=%s.', c);
        continue
    end
    thresh(i) = t(1);
end

disp('--- Contact alignment check (requested order -> threshold) ---');
disp(table(contacts_tbl, thresh, 'VariableNames', {'Contact','ClinAnyThreshold'}));

% -------- interpolate NaN-robust on logit scale
y_interp   = nan(numel(x_interp), n);
yCI_interp = nan(numel(x_interp), n, 2);

for i = 1:n
    yi = y(:,i); li = yCI(:,i,1); ui = yCI(:,i,2);

    valid = ~(isnan(yi) | isnan(li) | isnan(ui));
    xv = x(valid);

    if numel(xv) < 2
        warning('Not enough valid points to interpolate for Contact=%s.', contacts_tbl(i));
        continue
    end

    yiL = prob2logit(yi(valid));
    liL = prob2logit(li(valid));
    uiL = prob2logit(ui(valid));

    if showcase.DoExtrap
        inRange = true(size(x_interp));

        y_interp(:,i) = logit2prob( ...
            interp1(xv, yiL, x_interp, showcase.InterpMethod, 'extrap') );

        yCI_interp(:,i,1) = logit2prob( ...
            interp1(xv, liL, x_interp, showcase.InterpMethod, 'extrap') );

        yCI_interp(:,i,2) = logit2prob( ...
            interp1(xv, uiL, x_interp, showcase.InterpMethod, 'extrap') );
    else
        inRange = (x_interp >= min(xv)) & (x_interp <= max(xv));

        tmp = nan(size(x_interp));
        tmp(inRange) = interp1(xv, yiL, x_interp(inRange), showcase.InterpMethod);
        y_interp(:,i) = logit2prob(tmp);

        tmp = nan(size(x_interp));
        tmp(inRange) = interp1(xv, liL, x_interp(inRange), showcase.InterpMethod);
        yCI_interp(:,i,1) = logit2prob(tmp);

        tmp = nan(size(x_interp));
        tmp(inRange) = interp1(xv, uiL, x_interp(inRange), showcase.InterpMethod);
        yCI_interp(:,i,2) = logit2prob(tmp);
    end
end


% Guard against CI inversion after interpolation.
lo = min(yCI_interp(:,:,1), yCI_interp(:,:,2));
hi = max(yCI_interp(:,:,1), yCI_interp(:,:,2));
if any(lo > hi, "all")
    warning('CI inversion detected after interpolation (should not happen after min/max).');
end
yCI_interp = cat(3, lo, hi);

% -------- plot
figure; hold on

scale = 1;
ylab = 'probability of capsule effects';
if showcase.YAsPercent
    scale = 100;
    ylab = 'probability of capsule effects [%]';
end

% 1) plot lines ONCE and keep handles
ph = plot(x_interp, (scale*y_interp)', 'LineWidth', 1);

% get the exact colors that Matlab assigned
lineColors = vertcat(ph.Color);

legend(ph, contacts_tbl, 'AutoUpdate','off', 'Location','northeast');

% 2) CI shaded areas using EXACT same colors
for i = 1:n
    lo = scale*yCI_interp(:,i,1);
    hi = scale*yCI_interp(:,i,2);

    if all(isnan(lo)) || all(isnan(hi))
        continue
    end

    % ensure correct order
    lo2 = min(lo,hi);
    hi2 = max(lo,hi);

    fill([x_interp, fliplr(x_interp)], ...
         [lo2', fliplr(hi2')], ...
         lineColors(i,:), 'FaceAlpha', 0.25, 'EdgeColor','none');
end

% 3) bring lines back to front (NO re-plot)
uistack(ph,'top');

xlabel('stimulation amplitude [mA]');
ylabel(ylab);

% 4) clinical thresholds markers (+ optional vertical lines)
probthresh = nan(n,1);
for i = 1:n
    if isnan(thresh(i)) || all(isnan(y_interp(:,i))), continue; end
    [~, idx] = min(abs(x_interp - thresh(i)));
    probthresh(i) = y_interp(idx,i);

    if showcase.ShowThreshLines
        xline(thresh(i), '-', 'Color', lineColors(i,:), 'LineWidth', 1, 'Alpha', 0.25);
    end
end
scatter(thresh, scale*probthresh, 40, lineColors, 'filled');


end
