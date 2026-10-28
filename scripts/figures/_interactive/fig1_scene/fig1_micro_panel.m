function fig1_micro_panel(fibsample, nsample, segColor, actVec, actCol, nm, pos, out)
o = plotCSTCrossSection(fibsample(1:nsample), 0.35, segColor, 'Seed', 2, 'AxonLighten', 0.55, 'ActivationVec', actVec, 'ActivatedColor', actCol);
f = gcf; set(f,'Units','pixels','Position',pos,'Name',['Fig1 micro ' nm],'PaperPositionMode','auto'); drawnow;
print(f, [out 'Fig1_micro_' nm '.png'], '-dpng', '-r120'); savefig(f, [out 'Fig1_micro_' nm '.fig']);
fprintf('  micro %-18s activated fraction %.2f\n', nm, mean(o.isActivated));
end
