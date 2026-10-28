import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
rf = findobj(0,'Type','figure','-regexp','Name','Electrode-Scene'); rf = rf(1); ax = findobj(rf,'Type','axes'); ax = ax(1);
opts = getappdata(rf,'options'); if isempty(opts), fprintf('options: none\n'); else fprintf('scene native=%d, space=%s\n', opts.native, ea_getspace); end
el = getappdata(rf,'elstruct'); if ~isempty(el), c = el(1).coords_mm; for sd = 1:numel(c), if ~isempty(c{sd}), fprintf('electrode side %d: contact1 at [%.1f %.1f %.1f]\n', sd, c{sd}(1,:)); end; end; end
addpath('<CAPSPAM_ROOT>\src\figures');
cdir = '<LEADDBS_ROOT>\connectomes\dMRI_MultiTract\PLIC_Sahin2026';
roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
teal = [0.15 0.35 0.40;0.20 0.40 0.45;0.25 0.45 0.50;0.30 0.50 0.55;0.35 0.55 0.60;0.40 0.60 0.65;0.50 0.65 0.70;0.60 0.70 0.75;0.70 0.75 0.80;0.80 0.80 0.85];
set(rf,'CurrentAxes',ax); set(0,'CurrentFigure',rf); hold(ax,'on');
for seg = 1:10
    k = 11 - seg; S = load(fullfile(cdir, sprintf('Seg_%s_left.mat', roman{seg})));
    fib = S.fibers; [~,~,ix] = unique(fib(:,4)); fibidx = accumarray(ix,1);
    t0 = tic; h = ea_showfiber(fib(:,1:3), fibidx, teal(k,:), 0.6); 
    set(h,'DisplayName',sprintf('CSTd_%d_left',k),'Tag',sprintf('CSTd_%d_left',k));
    fprintf('Seg_%-4s -> CSTd_%2d_left: %6d vertices, %.1f s\n', roman{seg}, k, size(h.Vertices,1), toc(t0));
end
t0 = tic; drawnow; fprintf('drawnow after adding: %.1f s\n', toc(t0));
set(ax,'SortMethod','childorder');
t0 = tic; colorcode_tracts_tealsegments(ax); drawnow; fprintf('colorcode_tracts_tealsegments + drawnow: %.1f s\n', toc(t0));
"""
t=time.time(); eng.eval(code, nargout=0); print('total %.1fs' % (time.time()-t))
