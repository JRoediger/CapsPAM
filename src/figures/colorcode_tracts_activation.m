function colorcode_tracts_activation(im, v, vmax, flipmap, cmapName, gamma)
% colorcode_tracts_activation(im [, v [, vmax [, flipmap [, cmapName [, gamma]]]]])
%
% gamma: exponent applied to v/vmax before colour lookup (default 0.6, lifts
%        low values; Fig. 4). Use 1 for the linear mapping of Fig. 1.
%
% cmapName: 'apricot' (default), 'red' (cmap_pred_gray_red, Fig. 4 coefficients)
%           or 'blue' (cmap_act_gray_blue, Fig. 4 fiber activation).
%
% If v is provided (10 values, activation in percent), segments are colored
% by activation using a continuous colormap. vmax defines the activation
% value that maps to the maximum color (saturation). Values > vmax saturate.
%
% Example:
%   colorcode_tracts_activation(im, v, 20)  % 20% maps to max color
%
% If v is omitted/empty -> original discrete segment coloring.

Patches = findobj(get(im, 'Children'), 'flat', 'Type', 'Patch');

use_activation = (nargin >= 2) && ~isempty(v);

% --- Default vmax ---
if nargin < 3 || isempty(vmax)
    vmax = 100;
end
if vmax <= 0
    error('vmax must be > 0');
end

% --- Original discrete segment colors (fallback) ---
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

% alpha settings
alpha_vals = linspace(0.6, 0.6, 10);

% --- Activation colormap (100 steps) ---
% (warm "apricot/terracotta" family)
bg = [0.95 0.95 0.95];
if nargin < 4 || isempty(flipmap), flipmap = 0; end
if nargin < 5 || isempty(cmapName), cmapName = 'apricot'; end
if nargin < 6 || isempty(gamma), gamma = 0.6; end
switch lower(cmapName)
    case 'red',  cmapAct = cmap_pred_gray_red(100, bg, flipmap);
    case 'blue', cmapAct = cmap_act_gray_blue(100, bg, flipmap);
    otherwise,   cmapAct = cmap_activation_apricot(100, bg);
end

if use_activation
    v = v(:);
    if numel(v) ~= 10
        error('Input v must have 10 elements (percent activation for segments 1..10).');
    end
    v = max(0, v); % clamp low; high handled via vmax saturation
end

for k = 1:10
    for hemi = ["left","right"]
        name = sprintf('CSTd_%d_%s', k, hemi);

        p = findobj(Patches, 'DisplayName', name);
        if isempty(p)
            warning('Patch not found: %s', name);
            continue
        end

        if use_activation
            % Map v(k) in [0..vmax] to [1..N]
            t = (v(k) / vmax) ^ gamma;
            t = max(0, min(1, t)); % saturate > vmax
            idx = 1 + round(t * (size(cmapAct,1)-1));
            facecol = cmapAct(idx,:);
        else
            facecol = fiber10(k,:);
        end

        edgecol = facecol * 0.95;
        % edgecol = facecol * 0.85;

        set(p, ...
            'FaceColor', facecol, ...
            'EdgeColor', edgecol, 'LineWidth', 0.1, ...
            'FaceAlpha', alpha_vals(k), ...
            'SpecularStrength', 0.25, ...
            'DiffuseStrength', 0.9, ...
            'AmbientStrength', 0.35, ...
            'SpecularExponent', 15);
    end
end

end


% =========================
% Helpers (local functions)
% =========================
function cmap = cmap_activation_apricot(n, bg)
if nargin < 1, n = 100; end
if nargin < 2, bg = [0.95 0.95 0.95]; end

hex = { ...
    '#efe6dc' ... % 0%
    '#e7d2bf' ...
    '#d9b192' ...
    '#c98963' ...
    '#a85e3d' ...
    '#6f2f22' ... % 100%
    };

A  = hex2rgb_mat(hex);
xA = linspace(0,1,size(A,1));
x  = linspace(0,1,n);

cmap = interp1(xA, A, x, 'pchip');
cmap = min(max(cmap,0),1);

% ensure first color is distinguishable from bg
if norm(cmap(1,:) - bg) < 0.04
    cmap(1,:) = max(0, bg - 0.06);
end
end

function rgb = hex2rgb_mat(hexcell)
rgb = zeros(numel(hexcell),3);
for i = 1:numel(hexcell)
    h = char(hexcell{i}); h(h=='#') = [];
    rgb(i,:) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end
