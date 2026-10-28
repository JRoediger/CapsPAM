import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
sp = r"<OUT_DIR>"
code = r"""
addpath('SP'); out = 'SP\panels\';
close(findobj(0,'Type','figure','-regexp','Name','^Fig1 (micro|inset) vta_(plic|seg)'));
segColor = [0.25 0.45 0.50]; actCol = [156 83 53]/255; microPos = [1 49 2752 1029];
% arc: radius 400 um (visible bend; true 200 V/m radius would be ~3500 um), contact side to the right
fig1_micro_vta_border(fibsample, nsample, segColor, actCol, 'vta_border_bad_2B', microPos, out, 400, 0);
fig1_micro_vta_border(fibsample, nsample, segColor, actCol, 'vta_border_fav_1A', microPos, out, 400, 0);
fprintf('done\n');
""".replace('SP', sp)
t=time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
