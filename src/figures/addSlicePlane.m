function hPlane = addSlicePlane(ax, Z, xlimXY, ylimXY, style)
% addSlicePlane  Adds a rectangular slice plane to an axes.
%
% USAGE:
%   hPlane = addSlicePlane(gca, -30, [2.5 22.5], [-22.5 2.5]);
%   hPlane = addSlicePlane(gca, -30, [2.5 22.5], [-22.5 2.5], styleStruct);

    % ---- defaults -------------------------------------------------------
    defaults.FaceColor = [0.90 0.90 0.90];
    defaults.FaceAlpha = 0.18;
    defaults.EdgeColor = [0.70 0.70 0.70];
    defaults.LineWidth = 0.8;

    if nargin < 5 || isempty(style)
        style = defaults;
    else
        fn = fieldnames(defaults);
        for k = 1:numel(fn)
            if ~isfield(style, fn{k})
                style.(fn{k}) = defaults.(fn{k});
            end
        end
    end

    % ---- plane geometry -------------------------------------------------
    x1 = xlimXY(1); x2 = xlimXY(2);
    y1 = ylimXY(1); y2 = ylimXY(2);

    X = [x1 x2 x2 x1];
    Y = [y1 y1 y2 y2];
    Zc = Z * ones(1,4);

    % ---- create patch ---------------------------------------------------
    hPlane = patch(ax, X, Y, Zc, style.FaceColor, ...
        'FaceAlpha', style.FaceAlpha, ...
        'EdgeColor', style.EdgeColor, ...
        'LineWidth', style.LineWidth, ...
        'FaceLighting', 'none', ...
        'PickableParts', 'none', ...
        'HitTest', 'off', ...
        'DisplayName', 'SlicePlane');
end
