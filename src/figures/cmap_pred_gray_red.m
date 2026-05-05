
function cmap = cmap_pred_gray_red(n, bg, flipmap)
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

if flipmap
    cmap = flipud(cmap);
end
end

function rgb = hex2rgb_mat(hexcell)
rgb = zeros(numel(hexcell),3);
for i = 1:numel(hexcell)
    h = char(hexcell{i}); h(h=='#') = [];
    rgb(i,:) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end