function cmap = cmap_act_gray_blue(n, bg, flipmap)
% Mean fiber activation: light gray -> dark steel blue
% Analogous to cmap_pred_gray_red but in steel blue family
if nargin < 1, n = 100; end
if nargin < 2, bg = [0.95 0.95 0.95]; end
if nargin < 3, flipmap = 0; end

hex = { ...
    '#d7d7d7' ... % 0%  – same gray anchor as red version
    '#c4ccd4' ... %     – hint of cool gray
    '#8a9fb5' ... %     – muted steel
    '#4e6f8a' ... %     – medium steel blue
    '#1e3a52' ... % 100% – dark navy steel
    };

A  = hex2rgb_mat(hex);
xA = linspace(0, 1, size(A,1));
x  = linspace(0, 1, n);

cmap = interp1(xA, A, x, 'pchip');
cmap = min(max(cmap, 0), 1);

% ensure low end still visible on bg
if norm(cmap(1,:) - bg) < 0.04
    cmap(1,:) = max(0, bg - 0.10);
end

if flipmap
    cmap = flipud(cmap);
end
end

function rgb = hex2rgb_mat(hexcell)
rgb = zeros(numel(hexcell), 3);
for i = 1:numel(hexcell)
    h = char(hexcell{i}); h(h=='#') = [];
    rgb(i,:) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end
