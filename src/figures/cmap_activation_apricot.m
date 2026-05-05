
function cmap = cmap_activation_apricot(n, bg)
if nargin < 1, n = 100; end
if nargin < 2, bg = [0.95 0.95 0.95]; end
hex = { ...
    '#efe6dc' ...
    '#e7d2bf' ...
    '#d9b192' ...
    '#c98963' ...
    '#a85e3d' ...
    '#6f2f22' ...
    };
A  = hex2rgb_mat(hex);
xA = linspace(0,1,size(A,1));
x  = linspace(0,1,n);
cmap = interp1(xA, A, x, 'pchip');
cmap = min(max(cmap,0),1);
% keep 0% distinguishable from bg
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