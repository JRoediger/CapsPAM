import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
addpath('<EXTERNAL_ARCHIVE>');
out = '<OUT_DIR>\';
rf = findobj(0,'Type','figure','-regexp','Name','Electrode-Scene'); rf = rf(1); ax = findobj(rf,'Type','axes'); ax = ax(1); set(0,'CurrentFigure',rf); set(rf,'CurrentAxes',ax);
Code = '<SUBJECT>'; Side = 'left';
Rbad  = extract_site_activation(d, PAM, wPAM, s, Code, Side, '6', 3.0);   % 2B, asterisk
Rgood = extract_site_activation(d, PAM, wPAM, s, Code, Side, '2', 3.0);   % 1A, plus
fprintf('2B at 3 mA, weighted act (I..X): %s\n', sprintf('%5.1f ', Rbad.actSeg));
fprintf('per-diameter act 2..10 um, whole PLIC : %s\n', sprintf('%5.1f ', Rbad.actDiamPLIC));
[~, kmax] = max(Rbad.act); fprintf('per-diameter act 2..10 um, segment %s (CSTd_%d): %s\n', 'I'+0, kmax, sprintf('%5.1f ', Rbad.actDiam(:, kmax)'));
fprintf('Firmin weights: %s\n', sprintf('%.3f ', Rbad.fibdist));
%% macro scene styling (as Methods_figures_creator / setdefaultsetting_efield), without crop
plane = 1; zCoord = -7.8; xLim = [-21 -4.5]; yLim = [-21 -4];
setdefaultsetting_efield(ax, plane, false);
delete(findobj(ax,'DisplayName','SlicePlane'));
addSlicePlane(ax, zCoord, xLim, yLim, struct('FaceColor',[0.85 0.85 0.85],'FaceAlpha',0.25,'EdgeColor',[0.5 0.5 0.5],'LineWidth',0.8));
colorcode_tracts_activation(ax, Rbad.act, 30, 0);          % apricot, vmax 30 as in Fig. 1
set(ax,'CameraTarget',[-14 -14 -4],'CameraPosition',[-14 -14 -4] + 90*[-0.55 -0.70 0.45],'CameraViewAngle',9,'CameraUpVector',[0 0 1]);
drawnow; exportgraphics(ax, [out 'fig1_macro_2B.png'], 'Resolution', 110);
%% meso slice
ax2 = makeMesoSlice(ax, zCoord, xLim, yLim); f2 = ax2.Parent; set(f2,'Name','Meso slice 2B 3 mA'); drawnow;
exportgraphics(f2, [out 'fig1_meso_2B.png'], 'Resolution', 110);
%% micro panel: Firmin sample as in the archived driver
S = load('<CAPSPAM_ROOT>\reference_data\FirminLilacHistogram.mat');
nsample = 4000; bins = 0.1:0.1:15; fibdist_abs = nan(length(bins),1);
for ci = 1:length(bins), fibdist_abs(ci) = sum(S.Firminlilachistogram1(S.Firminlilachistogram1(:,1) < bins(ci), 2)); end
fibdist_abs = fibdist_abs / fibdist_abs(end); [fibdist_abs, uIdx] = unique(fibdist_abs, 'last'); bins = bins(uIdx);
rng(1); fibsample = interp1(fibdist_abs, bins, rand(nsample*100,1), 'linear', 'extrap'); fibsample(fibsample < 0.1 | fibsample > 15) = [];
segColor = [0.25 0.45 0.50];
actVecPLIC = Rbad.actDiamPLIC;                      % whole-PLIC per-diameter activation
actVecSeg  = Rbad.actDiam(:, kmax)';               % most activated segment
o1 = plotCSTCrossSection(fibsample(1:nsample), 0.35, segColor, 'Seed', 2, 'AxonLighten', 0.55, 'RelaxIters', 0, 'ActivationVec', actVecPLIC);
set(gcf,'Name','Micro 2B 3 mA, whole-PLIC activation'); exportgraphics(gca, [out 'fig1_micro_2B_plic.png'], 'Resolution', 70);
o2 = plotCSTCrossSection(fibsample(1:nsample), 0.35, segColor, 'Seed', 2, 'AxonLighten', 0.55, 'RelaxIters', 0, 'ActivationVec', actVecSeg);
set(gcf,'Name','Micro 2B 3 mA, most activated segment'); exportgraphics(gca, [out 'fig1_micro_2B_seg.png'], 'Resolution', 70);
h = plotAxonDiameterHistogram(fibsample, segColor, 'Bins', 50, 'FigSize', [420 280], 'ActivationVec', actVecSeg); set(h.figure,'Name','Inset: activation vs diameter (segment)');
fprintf('fraction of drawn fibres activated: whole-PLIC %.2f, segment %.2f\n', mean(o1.isActivated), mean(o2.isActivated));
fprintf('done\n');
"""
t=time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
