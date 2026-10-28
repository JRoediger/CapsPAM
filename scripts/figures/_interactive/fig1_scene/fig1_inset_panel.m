function fig1_inset_panel(actVec, lineCol, ylab, nm, pos, out)
f = figure('Color','w','Units','pixels','Position',pos,'Name',['Fig1 inset ' nm]); ax = axes(f);
x = linspace(0, 10.5, 300); y = interp1([0 1 2:10], [0 0 actVec(:)'], x, 'pchip'); y = max(0, min(100, y));
plot(ax, x, y, '-', 'Color', lineCol, 'LineWidth', 2); set(ax,'XLim',[0 10.5],'YLim',[0 100],'YTick',0:25:100,'XTick',0:2:10,'FontSize',15,'Box','off','TickDir','out');
xlabel(ax,'Axon diameter (\mum)'); ylabel(ax, ylab); set(ax,'Units','pixels','Position',[76 66 324 194]); drawnow;
print(f, [out 'Fig1_inset_' nm '.png'], '-dpng', '-r120'); print(f, [out 'Fig1_inset_' nm '.svg'], '-dsvg', '-painters'); savefig(f, [out 'Fig1_inset_' nm '.fig']);
end
