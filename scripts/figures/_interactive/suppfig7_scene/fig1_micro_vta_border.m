function o = fig1_micro_vta_border(fibsample, nsample, segColor, actCol, nm, pos, out, R_um, theta_deg, lineCol, lineW)
% Micro cross-section cut at the VTA border: a gently curved isoline
% (circle of radius R_um, centre towards the contact at angle theta_deg)
% crosses the box through its centre; fibres inside are activated,
% irrespective of diameter, all others inactive.
if nargin < 8  || isempty(R_um),     R_um = 400;  end
if nargin < 9  || isempty(theta_deg), theta_deg = 0; end
if nargin < 10 || isempty(lineCol),  lineCol = [0.55 0.15 0.15]; end
if nargin < 11 || isempty(lineW),    lineW = 4; end
o = plotCSTCrossSection(fibsample(1:nsample), 0.35, segColor, 'Seed', 2, 'AxonLighten', 0.55, ...
    'ActivationVec', zeros(1,9), 'ActivatedColor', actCol);
f = gcf; ax = gca; L = o.boxSize_um;
c0 = [L L]/2 + R_um * [cosd(theta_deg) sind(theta_deg)];          % circle centre (contact side)
inside = hypot(o.centers_xy_um(:,1) - c0(1), o.centers_xy_um(:,2) - c0(2)) < R_um;
actRGB = actCol(:)'; axRGB = min(max(actRGB + o.params.AxonLighten * (1 - actRGB), 0), 1);
set(o.handles.myelin(inside), 'FaceColor', actRGB); set(o.handles.axon(inside), 'FaceColor', axRGB);
% arc through the box
ph = linspace(0, 2*pi, 4000); xa = c0(1) + R_um*cos(ph); ya = c0(2) + R_um*sin(ph);
m = xa >= 0 & xa <= L & ya >= 0 & ya <= L; xa(~m) = NaN; ya(~m) = NaN;
plot(ax, xa, ya, '-', 'Color', lineCol, 'LineWidth', lineW);
o.isActivated = inside;
set(f,'Units','pixels','Position',pos,'Name',['Fig1 micro ' nm],'PaperPositionMode','auto'); drawnow;
print(f, [out 'Fig1_micro_' nm '.png'], '-dpng', '-r120'); savefig(f, [out 'Fig1_micro_' nm '.fig']);
fprintf('  micro %-22s R=%g um theta=%g: activated fraction %.2f (sagitta over box %.1f um)\n', nm, R_um, theta_deg, mean(inside), R_um - sqrt(R_um^2 - (L/2)^2));
end
