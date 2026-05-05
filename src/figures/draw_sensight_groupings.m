function draw_sensight_groupings_2d()

modes  = {'all','level','directional','within'};
titles = {'All contacts','Contact level','Directional contacts','Directional within level'};

fig = figure('Color','w','Units','centimeters','Position',[2 2 18 6.5]);
tl = tiledlayout(1,4,'TileSpacing','compact','Padding','compact');

for k = 1:4
    nexttile; hold on; axis equal off
    draw_lead_2d(modes{k});
    title(titles{k},'FontWeight','normal','FontSize',10)
    xlim([-1.6 1.6]); ylim([-1.2 9.5])
end

exportgraphics(fig,'sensight_groupings.pdf','ContentType','vector')
end

% =====================================================================
function draw_lead_2d(mode)
% Geometry (arbitrary units, chosen for visual clarity)
W   = 1.2;          % lead width (= projected diameter)
cH  = 1.5;          % contact height
gap = 0.5;          % gap between contacts
segW = W/3;         % one directional segment
shaftAbove = 1.6;

% z-positions
z1 = [0          cH];               % tip ring
z2 = [z1(2)+gap  z1(2)+gap+cH];     % level 2 directional
z3 = [z2(2)+gap  z2(2)+gap+cH];     % level 3 directional
z4 = [z3(2)+gap  z3(2)+gap+cH];     % top ring

[col1, col234, col567, col8, fade] = colors_for(mode);

lw   = 0.9;
edge = [0.10 0.10 0.12];

% --- Shaft above top contact: thin outline, no fill ---
draw_rect(-W/2, z4(2), W, shaftAbove, [1 1 1], edge, lw);

% --- Tip half-circle + ring contact 1 ---
draw_tip(W, col1, edge, lw, fade.c1);
draw_rect(-W/2, z1(1), W, cH, col1, edge, lw, fade.c1);

% --- Insulation gaps (outline only) ---
draw_rect(-W/2, z1(2), W, gap, [1 1 1], edge, lw);
draw_rect(-W/2, z2(2), W, gap, [1 1 1], edge, lw);
draw_rect(-W/2, z3(2), W, gap, [1 1 1], edge, lw);

% --- Level 2: 3 segments side by side ---
for s = 1:3
    x0 = -W/2 + (s-1)*segW;
    draw_rect(x0, z2(1), segW, cH, col234(s,:), edge, lw, fade.dir2);
end

% --- Level 3: 3 segments side by side ---
for s = 1:3
    x0 = -W/2 + (s-1)*segW;
    draw_rect(x0, z3(1), segW, cH, col567(s,:), edge, lw, fade.dir3);
end

% --- Top ring contact ---
draw_rect(-W/2, z4(1), W, cH, col8, edge, lw, fade.c8);

% --- "within level" brackets on the right ---
if strcmp(mode,'within')
    bx = W/2 + 0.15;
    draw_bracket(bx, z2(1), z2(2));
    draw_bracket(bx, z3(1), z3(2));
end
end

% =====================================================================
function [c1, c234, c567, c8, fade] = colors_for(mode)
% Schematic palette, more saturated than the previous version.
% Position hues (A/B/C) consistent across levels; level differentiated by brightness.
A = [0.13 0.40 0.67];   % deep blue
B = [0.00 0.55 0.42];   % deep teal-green
C = [0.72 0.20 0.45];   % deep magenta

dark = @(c) 0.72*c;     % level 3 = darker

L1 = [A; B; C];
L2 = [dark(A); dark(B); dark(C)];

tipC = [0.20 0.20 0.22];
topC = [0.55 0.55 0.58];
off  = [1.00 1.00 1.00];   % "not in analysis" = white with outline

fade = struct('c1',false,'c8',false,'dir2',false,'dir3',false);

switch mode
    case 'all'
        c1 = tipC;  c234 = L1;  c567 = L2;  c8 = topC;

    case 'level'
        % 4 levels = 4 distinct colors (tip & top keep their grey shades,
        % the two directional levels each get one color)
        c1   = tipC;
        c234 = repmat(A,3,1);
        c567 = repmat(dark(C),3,1);
        c8   = topC;

    case 'directional'
        c1 = off;  c234 = L1;  c567 = L2;  c8 = off;
        fade.c1 = true; fade.c8 = true;

    case 'within'
        c1 = off;  c234 = L1;  c567 = L2;  c8 = off;
        fade.c1 = true; fade.c8 = true;
end
end

% =====================================================================
function draw_rect(x, y, w, h, fc, ec, lw, varargin)
faded = ~isempty(varargin) && varargin{1};
if faded
    fc = [1 1 1];
    ec = [0.65 0.65 0.68];
end
rectangle('Position',[x y w h], ...
    'FaceColor',fc,'EdgeColor',ec,'LineWidth',lw);
end

function draw_tip(W, fc, ec, lw, faded)
if faded
    fc = [1 1 1];
    ec = [0.65 0.65 0.68];
end
th = linspace(pi, 2*pi, 60);
r  = W/2;
x  = r*cos(th);
y  = r*sin(th)*0.9;     % slightly flattened
patch([x -r r],[y 0 0], fc,'EdgeColor',ec,'LineWidth',lw);
end

function draw_bracket(x, y0, y1)
col = [0.10 0.10 0.12];
lw  = 0.9;
tick = 0.10;
plot([x x],[y0 y1],'-','Color',col,'LineWidth',lw);
plot([x x+tick],[y0 y0],'-','Color',col,'LineWidth',lw);
plot([x x+tick],[y1 y1],'-','Color',col,'LineWidth',lw);
plot([x-tick x],[(y0+y1)/2 (y0+y1)/2],'-','Color',col,'LineWidth',lw);
end
