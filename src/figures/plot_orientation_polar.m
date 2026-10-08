function h = plot_orientation_polar(post, varargin)
% PLOT_ORIENTATION_POLAR  Polar scatter of threshold vs. electrode contact
% rotation angle (WP-G, R2-5).
%
%   h = plot_orientation_polar(post)
%   h = plot_orientation_polar(post, 'FigSize', [800 380])
%
%   post : table with one row per directional contact, columns
%            angle_deg - rotation angle (deg), 0 = facing MNI anterior,
%                        from contact_rotation_angle.m
%            ClinAny   - observed threshold (mA)
%            yhat      - predicted threshold (mA)
%
% Two polar scatter panels side by side: observed threshold vs. angle, and
% predicted threshold vs. angle, sharing a radial (mA) scale.
%
% OPTIONAL (Name-Value)
%   'FigSize' : [w h] in pixels (default [800 380])
%   'Color'   : marker RGB (default [0.13 0.40 0.67], deep blue)
%
% OUTPUT
%   h.figure, h.axObs, h.axPred

p = inputParser;
p.addRequired('post', @istable);
p.addParameter('FigSize', [800 380], @(x) isnumeric(x) && numel(x)==2);
p.addParameter('Color', [0.13 0.40 0.67], @(x) isnumeric(x) && numel(x)==3);
p.parse(post, varargin{:});
S = p.Results;

valid = ~isnan(post.angle_deg);
theta = deg2rad(post.angle_deg(valid));
obs   = post.ClinAny(valid);
pred  = post.yhat(valid);

rmax = max([obs; pred], [], 'omitnan') * 1.05;

h.figure = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 S.FigSize]);

h.axObs = polaraxes(h.figure, 'Position', [0.06 0.12 0.4 0.78]);
hold(h.axObs, 'on');
polarscatter(h.axObs, theta, obs, 36, S.Color, 'filled', 'MarkerFaceAlpha', 0.7);
h.axObs.RLim = [0 rmax];
h.axObs.ThetaZeroLocation = 'top';   % 0 deg (anterior) points up
h.axObs.ThetaDir = 'clockwise';
title(h.axObs, 'Observed threshold (mA)', 'FontWeight', 'normal');

h.axPred = polaraxes(h.figure, 'Position', [0.56 0.12 0.4 0.78]);
hold(h.axPred, 'on');
polarscatter(h.axPred, theta, pred, 36, S.Color, 'filled', 'MarkerFaceAlpha', 0.7);
h.axPred.RLim = [0 rmax];
h.axPred.ThetaZeroLocation = 'top';
h.axPred.ThetaDir = 'clockwise';
title(h.axPred, 'Predicted threshold (mA)', 'FontWeight', 'normal');

end
