import matlab.engine
eng = matlab.engine.connect_matlab('scene')
eng.eval(r"""
h = openfig('<FIG_OUT>\Fig_1B2.fig','invisible');
sc = findobj(h,'Type','scatter'); sc = sc(arrayfun(@(s) numel(s.XData) > 1000, sc));
X = sc.XData(:); Y = sc.YData(:); C = sc.CData; close(h);
[U,~,ic] = unique(round(C,4),'rows');
cm = cmap_activation_apricot(100, [0.95 0.95 0.95]);
rf = findobj(0,'Type','figure','-regexp','Name','Electrode-Scene'); rf = rf(1); ax = findobj(rf,'Type','axes'); ax = ax(1);
segc = nan(10,2);
for k = 1:10
    p = findobj(ax,'Type','Patch','DisplayName',sprintf('CSTd_%d_left',k)); V = p.Vertices; m = abs(V(:,3)+7.8) < 0.4; segc(k,:) = mean(V(m,1:2),1);
end
act = [2.2 3.7 4.7 5.8 8.3 14.5 22.4 26.6 17.1 9.9];
fprintf('colour  n      centroid(x,y)      nearest seg   t(idx)   act\n');
tobs = nan(10,1); nobs = zeros(10,1);
for u = 1:size(U,1)
    m = ic == u; cxy = [mean(X(m)) mean(Y(m))];
    [~, idx] = min(sum((cm - U(u,:)).^2, 2)); t = (idx-1)/99;
    d = vecnorm(segc - cxy, 2, 2); [dmin, k] = min(d);
    fprintf('[%.3f %.3f %.3f] %6d  [%6.2f %6.2f]  CSTd_%-2d (d=%.2f)  %.3f  %5.1f\n', U(u,:), nnz(m), cxy, k, dmin, t, act(k));
    if nnz(m) > nobs(k), tobs(k) = t; nobs(k) = nnz(m); end
end
% colour-cluster assignment by position is ambiguous for merged colours; also match by rank
fprintf('\nper-segment observed t: %s\n', sprintf('%.2f ', tobs));
fprintf('act sorted: %s\n', sprintf('%.1f ', sort(act)));
fprintf('t   sorted: %s\n', sprintf('%.2f ', sort(tobs)));
% grid fit of (vmax, gamma) on matched pairs
best = [inf 0 0];
for vm = [20 25 30 35 40 50 60 80 100]
    for g = 0.3:0.05:1.5
        tp = min(1, (act(:)/vm).^g); e = nanmean((tp - tobs).^2);
        if e < best(1), best = [e vm g]; end
    end
end
fprintf('best fit: vmax %g gamma %.2f (rmse %.3f)\n', best(2), best(3), sqrt(best(1)));
for vm = [30 100]
  for g = [0.4 0.5 0.6 0.8 1]
    tp = min(1,(act(:)/vm).^g); fprintf('  vmax %3g gamma %.1f rmse %.3f | pred t: %s\n', vm, g, sqrt(nanmean((tp-tobs).^2)), sprintf('%.2f ', tp));
  end
end
""", nargout=0)
