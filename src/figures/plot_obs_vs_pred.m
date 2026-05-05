function ax = plot_obs_vs_pred(y, yhat, opts)
%PLOT_OBS_VS_PRED Observed vs predicted with regression CI
% Axes fixed to [0 7], square, stats box bottom-right.

if nargin < 3, opts = struct(); end

%% axis / layout handling
if isfield(opts,'ax') && ~isempty(opts.ax)
    ax = opts.ax;
elseif isfield(opts,'tl') && isfield(opts,'tile')
    ax = nexttile(opts.tl, opts.tile);
elseif isfield(opts,'subplot') && numel(opts.subplot) == 3
    ax = subplot(opts.subplot(1), opts.subplot(2), opts.subplot(3));
else
    figure('Color','w');
    ax = axes();
end

%% defaults
if ~isfield(opts,'color'),       opts.color = [0.08 0.55 0.55]; end
if ~isfield(opts,'markerSize'),  opts.markerSize = 28; end
if ~isfield(opts,'markerAlpha'), opts.markerAlpha = 0.65; end
if ~isfield(opts,'lineWidth'),   opts.lineWidth = 2; end
if ~isfield(opts,'bandAlpha'),   opts.bandAlpha = 0.18; end
if ~isfield(opts,'ciAlpha'),     opts.ciAlpha = 0.05; end
if ~isfield(opts,'titleStr'),    opts.titleStr = ""; end

%% sanitize
y    = y(:);
yhat = yhat(:);
m = isfinite(y) & isfinite(yhat);
y = y(m); yhat = yhat(m);

hold(ax,'on');

%% scatter
scatter(ax, y, yhat, opts.markerSize, ...
    'MarkerFaceColor', opts.color, ...
    'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', opts.markerAlpha);

%% fixed axes — square, 0–7, ticks every 1
xlim(ax,[0 7]);
ylim(ax,[0 7]);
axis(ax,'square');
set(ax, 'XTick', 0:1:7, 'YTick', 0:1:7);

%% regression + CI (mean prediction)
if numel(y) >= 3
    tbl = table(y, yhat, 'VariableNames', {'obs','pred'});
    lm = fitlm(tbl, 'pred ~ obs');

    xg = linspace(0, 7, 200)';
    [yfit, yCI] = predict(lm, xg, 'Alpha', opts.ciAlpha);

    fill(ax, ...
        [xg; flipud(xg)], ...
        [yCI(:,1); flipud(yCI(:,2))], ...
        opts.color, ...
        'FaceAlpha', opts.bandAlpha, ...
        'EdgeColor', 'none');

    plot(ax, xg, yfit, '-', ...
        'Color', opts.color, ...
        'LineWidth', opts.lineWidth);
end

%% metrics
N = numel(y);
[R, p] = corr(y, yhat, 'Type','Pearson');
CODpct = 100 * (1 - sum((y - yhat).^2) / sum((y - mean(y)).^2));
MAE = mean(abs(yhat - y));

if p < 1e-3
    pStr = '< 0.001';
else
    pStr = sprintf('= %.3f', p);
end

txt = sprintf( ...
    'n = %d\nr = %.3f\np %s\nCOD = %.1f %%\nMAE = %.2f mA', ...
    N, R, pStr, CODpct, MAE);

text(ax, 0.62, 0.03, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','left', ...
    'Color',[0.15 0.15 0.15], ...
    'FontSize',10, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',4);

%% styling
grid(ax,'off');
ax.Box = 'on';
ax.TickDir = 'in';

xlabel(ax,'Observed motor threshold (mA)');
ylabel(ax,'Predicted motor threshold (mA)');
title(ax, opts.titleStr);

hold(ax,'off');
end