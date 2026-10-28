run('<CAPSPAM_ROOT>\setupPath.m');
dst = '<FIG_OUT>\';
cmap = cmap_activation_apricot(100, [0.95 0.95 0.95]);
% A: matches the new panels (and, de facto, the Fig. 1 meso/macro): 0-20 %, gamma 0.65, capped
make_capped_activation_colorbar(cmap, 20, 100, '', struct('gamma', 0.65, 'ticks', [0 5 10 15 20], 'label', '% fiber activation'));
f = gcf; print(f, [dst 'supplFig_8_colorbar_PAM_0-20_gamma065.svg'], '-dsvg', '-painters'); print(f, [dst 'supplFig_8_colorbar_PAM_0-20_gamma065.png'], '-dpng', '-r300'); close(f);
% B: the printed Fig. 1 bar for reference: 0-30 %, gamma 1
make_capped_activation_colorbar(cmap, 30, 100, '', struct('gamma', 1, 'ticks', [0 10 20 30], 'label', '% fiber activation'));
f = gcf; print(f, [dst 'supplFig_8_colorbar_PAM_0-30_gamma1_oldFig1.svg'], '-dsvg', '-painters'); close(f);
% C: VTA bar, 0-100 % linear, no cap
make_activation_colorbar(cmap, 100, '', struct('gamma', 1, 'ticks', [0 25 50 75 100], 'label', '% fibers above 200 V/m'));
f = gcf; print(f, [dst 'supplFig_8_colorbar_VTA_0-100.svg'], '-dsvg', '-painters'); print(f, [dst 'supplFig_8_colorbar_VTA_0-100.png'], '-dpng', '-r300'); close(f);
fprintf('colorbars exported\n');
