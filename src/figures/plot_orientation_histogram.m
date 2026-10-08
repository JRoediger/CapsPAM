function h = plot_orientation_histogram(angle_deg, varargin)
% PLOT_ORIENTATION_HISTOGRAM  Polar rose histogram of electrode rotational
% orientation (WP-G).
%
%   h = plot_orientation_histogram(angle_deg)
%   h = plot_orientation_histogram(angle_deg, 'BinWidth', 15)
%
%   angle_deg : vector of per-electrode rotation angles (deg), one value per
%               electrode -- use contact 2 ("A" segment, the device's
%               anterior-designated reference contact) so each electrode
%               contributes exactly one observation. 0 deg = facing MNI
%               anterior. Left-hemisphere angles MUST already be mirrored
%               (contact_rotation_angle.m, mirrorLeft=true) before calling
%               this -- pooling raw left+right angles silently cancels or
%               inverts real directional signal (see that function's header).
%
% OPTIONAL (Name-Value)
%   'BinWidth' : histogram bin width in degrees (default 15)
%   'FigSize'  : [w h] in pixels (default [420 420])
%   'Color'    : bar RGB (default [0.13 0.40 0.67], deep blue)
%
% OUTPUT
%   h.figure, h.axes

p = inputParser;
p.addRequired('angle_deg', @isvector);
p.addParameter('BinWidth', 15, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('FigSize', [420 420], @(x) isnumeric(x) && numel(x)==2);
p.addParameter('Color', [0.13 0.40 0.67], @(x) isnumeric(x) && numel(x)==3);
p.parse(angle_deg, varargin{:});
S = p.Results;

theta = deg2rad(angle_deg(~isnan(angle_deg)));

h.figure = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 S.FigSize]);
h.axes   = polaraxes(h.figure, 'Position', [0.1 0.1 0.8 0.8]);

polarhistogram(h.axes, theta, 'BinWidth', deg2rad(S.BinWidth), ...
    'FaceColor', S.Color, 'FaceAlpha', 0.75, 'EdgeColor', 'w', 'LineWidth', 0.5);

h.axes.ThetaZeroLocation = 'top';    % 0 deg (anterior) points up
h.axes.ThetaDir          = 'clockwise';
h.axes.ThetaTick         = 0:30:330;
title(h.axes, sprintf('Electrode orientation (n = %d, %d\\circ bins)', ...
    numel(theta), S.BinWidth), 'FontWeight', 'normal');

end
