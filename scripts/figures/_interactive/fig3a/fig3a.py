"""Fig. 3a: predicted motor contraction probability vs amplitude for the example lead
(oKcx left), all eight contacts, LOO predictions (dPAM/ovPAM must exist in the session).
Markers: * = 1B at 3 mA, + = 1A at 3 mA. Figure stays open ('Fig 3a')."""
import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
Code = '<SUBJECT>';
close(findobj(0,'Type','figure','Name','Fig 3a'));
sc = struct('Code', Code, 'Side', 'left', 'Contact', {{'8','5','6','7','2','3','4','1'}}, 'YAsPercent', true, 'ShowThreshLines', false, 'InterpMethod', 'pchip', 'DoExtrap', false);
plotprobprofiles_new(dPAM, ovPAM, sc);
f = gcf; ax = gca; set(f,'Name','Fig 3a','Color','w','Units','pixels','Position',[200 200 640 480]);
labels = {'3','2A','2B','2C','1A','1B','1C','0'};
cols = [0.75 0.75 0.75; 0.27 0.47 0.75; 0.18 0.62 0.47; 0.85 0.45 0.60; 0.20 0.30 0.55; 0.10 0.42 0.32; 0.55 0.25 0.40; 0.15 0.15 0.15];
ph = findobj(ax,'Type','line','-not','LineStyle','--'); ph = flipud(ph(1:8));         % the 8 curves in plotting order
fl = flipud(findobj(ax,'Type','patch'));
for i = 1:8, set(ph(i),'Color',cols(i,:),'LineWidth',1.6); if i <= numel(fl), set(fl(i),'FaceColor',cols(i,:),'FaceAlpha',0.18); end; end
sct = findobj(ax,'Type','scatter'); if ~isempty(sct), set(sct,'CData',cols,'SizeData',36); end
lg = legend(ph, labels, 'Location','northwest','Box','off','FontSize',9);
yline(ax, 50, '--', 'Color',[0.45 0.45 0.45], 'LineWidth',1);
set(ax,'XLim',[1 5],'YLim',[0 100],'YTick',0:20:100,'FontName','Arial','FontSize',11,'Box','off','TickDir','out','LineWidth',0.8);
xlabel(ax,'stimulation amplitude (mA)'); ylabel(ax,'predicted probability (%)');
% rug marks: amplitudes with observed contractions per contact (ClinAny == 1), coloured per contact, at the bottom
D = dPAM(dPAM.Code == categorical({Code}) & dPAM.Side == categorical({'left'}), :);
for i = 1:8
    c = sc.Contact{i}; r = D(string(D.Contact) == c & D.ClinAny == 1, :);
    a = min(r.Amplitude);  % threshold amplitude (first contraction)
    if ~isempty(a), line(ax, [a a], [0 4] + 0.6*(i-1), 'Color', cols(i,:), 'LineWidth', 1.5); end
end
% markers at 3 mA on the LOO curves: * = 1B (contact 3), + = 1A (contact 2)
p1B = D.yhat(string(D.Contact) == "3" & abs(D.Amplitude - 3) < 1e-6) * 100; p1A = D.yhat(string(D.Contact) == "2" & abs(D.Amplitude - 3) < 1e-6) * 100;
text(ax, 3, p1B + 4, '*', 'FontSize', 20, 'HorizontalAlignment', 'center', 'FontName', 'Arial');
text(ax, 3, p1A + 4, '+', 'FontSize', 16, 'HorizontalAlignment', 'center', 'FontName', 'Arial', 'FontWeight', 'bold');
out = '<FIG_OUT>\';
print(f, [out 'Fig_3A_rev.svg'], '-dsvg', '-painters'); print(f, [out 'Fig_3A_rev.png'], '-dpng', '-r300'); savefig(f, [out 'Fig_3A_rev.fig']);
fprintf('Fig 3a drawn; 1B at 3 mA = %.1f%%, 1A at 3 mA = %.1f%%; exported Fig_3A_rev.svg/.png/.fig\n', p1B, p1A);
"""
t = time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time() - t))
