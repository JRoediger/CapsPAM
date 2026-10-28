% fig5_mapping.m  —  Main Figure 5 bar panels, postoperative cohort (revision, 16 Oct 2026)
%
%   Panel a  Back-projected GLME coefficients at cond = 1 (postop), 95% delta-method CIs
%   Panel b  Mean fibre activation (%) per PLIC segment at the postoperative mean
%            motor threshold (3.3 mA), with 95% CIs
%
% Same pipeline as scripts/suppfig8_mapping_intraop.m (full-data fit of the
% primary model: train = 2, (cond|hemID)); only the plotted condition differs.
% Values must reproduce results/suppfig8_mapping_intraop/suppfig8_statistics.csv (postop rows)
% and Results 2.8 (peaks VIII = 0.31, IX = 0.35, X = 0.21).  Leaves the figure
% open and writes PNG/PDF/FIG + CSV to results/fig5_mapping/.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
outDir = fullfile(repoRoot, 'results', 'fig5_mapping'); if ~exist(outDir, 'dir'), mkdir(outDir); end
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10; settings.pamdata.Diam_run = 2:10; settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true; settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"}; settings.useemg = false; settings.train = 2;
settings.n.intra = 5054; settings.n.post = 2576;
settings.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
s = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov] = loadpamdata(s);
[PAM, s] = interpPAMdata(PAMload, s); PAM = reshape(PAM, [], s.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, s);
[wPAMpca, pcainfo] = applypcaonpam(wPAM, s);
for k = 1:s.ncomp
    d.(['PCAtract_', num2str(k)]) = wPAMpca(:, k);
    ov.(['PCAtract_', num2str(k)]) = mean(reshape(wPAMpca(:, k), 14, []))';
end
train = d(d.cond ~= s.train, :);
if s.hasRandomEffects
    glme = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial', 'FitMethod', 'Laplace');
else
    glme = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial');
end
kamp_post = mean(ov.ClinAny(ov.cond == 1), 'omitnan');
figs_before = findobj('Type', 'figure');                       % close only the helper figures created below
[bt_p, ~, ci_p, ~] = backproject_glme_cond(glme, pcainfo.coeff, 1);
close(setdiff(findobj('Type', 'figure'), figs_before));
btP = flipud(bt_p); ciP = flipud(ci_p);                       % I = anteromedial ... X = posterolateral
[avAct_p, ciAct_p] = getActAtAmplitude(wPAM, d, 1, kamp_post);
avP = flipud(avAct_p(:)); ciActP = flipud(ciAct_p);
roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
fprintf('\n=== Fig. 5, postoperative cohort: mean threshold %.2f mA ===\n', kamp_post);
fprintf('  %-5s %22s   %24s\n', 'Seg', 'coefficient [95% CI]', 'activation % [95% CI]');
for j = 1:10
    if ciP(j,1) > 0 || ciP(j,2) < 0, sig = '  *'; else, sig = ''; end
    fprintf('  %-5s %+7.3f [%+6.3f, %+6.3f]   %6.2f [%5.2f, %5.2f]%s\n', roman{j}, btP(j), ciP(j,1), ciP(j,2), avP(j), ciActP(j,1), ciActP(j,2), sig);
end
vmax_coef = ceil(max(abs(ciP(:))) * 20) / 20;
[ax1, ax2] = plot_anatomical_mapping(btP, ciP, avP, ciActP, 30);
ylim(ax1, [-0.1, vmax_coef]);
title(ax1, 'Back-projected coefficients (postoperative sub-cohort)', 'FontWeight', 'bold', 'FontSize', 13);
title(ax2, sprintf('Mean activation at %.1f mA (postoperative mean motor threshold)', kamp_post), 'FontWeight', 'bold', 'FontSize', 13);
text(ax1, -0.11, 1.08, 'a', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 14);
text(ax2, -0.11, 1.08, 'b', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 14);
fig = ancestor(ax1, 'figure'); set(fig, 'Name', 'Fig. 5 — anatomical mapping, postoperative', 'NumberTitle', 'off');
exportgraphics(fig, fullfile(outDir, 'fig5_mapping_postop.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'fig5_mapping_postop.png'), 'Resolution', 300);
savefig(fig, fullfile(outDir, 'fig5_mapping_postop.fig'));
stats = table(roman', btP, ciP(:,1), ciP(:,2), avP, ciActP(:,1), ciActP(:,2), 'VariableNames', ...
    {'segment','coefficient','coef_95CI_lower','coef_95CI_upper','mean_activation_pct','activation_95CI_lower','activation_95CI_upper'});
writetable(stats, fullfile(outDir, 'fig5_statistics_postop.csv'));
fprintf('\nOutputs written to %s\n', outDir);
