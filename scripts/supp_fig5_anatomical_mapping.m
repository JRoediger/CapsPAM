% supp_fig5_anatomical_mapping.m  —  Supplementary Figure 5 (NPJ Digital Medicine)
%
% Anatomical mapping of the joint GLM onto the 10 PLIC segments, for the
% INTRAOPERATIVE cohort.  Companion to main Figure 4 (postoperative cohort).
%
%   Panel a  Back-projected GLM coefficients at cond = 0 (intraop), bars with
%            95% CIs from the Delta Method.
%   Panel b  Mean fibre activation (%) per PLIC segment at the empirical
%            intraoperative mean motor threshold (≈ 3.9 mA), with 95% CIs.
%
% The figure reuses the existing back-projection (backproject_glme_cond.m),
% activation (getActAtAmplitude.m) and plotting (plot_anatomical_mapping.m)
% code paths — the joint GLM has cond * PC interaction terms, so the
% condition-specific effective coefficients for intraop are obtained from
% the same fit that generates main Figure 4 (no separate intraop-only model).
%
% ── Sanity check ─────────────────────────────────────────────────────────
% The script also back-projects the postop condition (cond = 1) and prints a
% side-by-side table so the user can verify that postop values reproduce
% main Figure 4 (peak segments VIII = 0.21, IX = 0.23 per Sec 3.7).  A
% discrepancy > 0.01 at the peak segments halts the script.

clearvars; close all; clc;

%% 0. Paths
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

outDir = fullfile(repoRoot, 'results', 'supp_fig5');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Settings (same as scripts/run_all.m §1–§2)
DATA_ROOT              = 'F:\IC-PAM\OGER_Analyse\Data';
settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca      = true;
settings.ncomp         = 4;
settings.SEtype        = {"Kapsel", "(Kapsel)"};
settings.useemg        = false;
settings.train         = 2;
settings.n.intra       = 5054;
settings.n.post        = 2576;
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 2. Data pipeline (same as run_all — no LOOCV, final model on all data)
s = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov]   = loadpamdata(s);
[PAM, s]           = interpPAMdata(PAMload, s);
PAM                = reshape(PAM, [], s.pamdata.nrun)';
wPAM               = ApplyDiamWeightPAM(PAM, s);

[wPAMpca, pcainfo] = applypcaonpam(wPAM, s);
for k = 1:s.ncomp
    d.(['PCAtract_',  num2str(k)]) = wPAMpca(:, k);
    ov.(['PCAtract_', num2str(k)]) = mean(reshape(wPAMpca(:, k), 14, []))';
end
train = d(d.cond ~= s.train, :);
glme  = fitglme(train, s.fm, 'link', 'logit', 'distribution', 'Binomial');

%% 3. Empirical mean motor thresholds per cohort
kamp_intra = mean(ov.ClinAny(ov.cond == 0), 'omitnan');
kamp_post  = mean(ov.ClinAny(ov.cond == 1), 'omitnan');
fprintf('\n=== Cohort mean motor thresholds ===\n');
fprintf('  intraop = %.3f mA (used for Supp Fig 5 Panel b)\n', kamp_intra);
fprintf('  postop  = %.3f mA (used for main Fig 4 Panel b)\n',  kamp_post);

%% 4. Back-project both conditions (sanity check against main Fig 4)
% backproject_glme_cond plots a diagnostic figure each call — suppress.
close(findobj('Type', 'figure'));
[bt_i, ~, ci_i, ~] = backproject_glme_cond(glme, pcainfo.coeff, 0);
[bt_p, ~, ci_p, ~] = backproject_glme_cond(glme, pcainfo.coeff, 1);
close(findobj('Type', 'figure'));

% Paper segment numbering: I = proximal, X = distal — flip to match.
btI = flipud(bt_i);  ciI = flipud(ci_i);
btP = flipud(bt_p);  ciP = flipud(ci_p);

%% 5. Mean activation per segment at cohort mean threshold
[avAct_i, ciAct_i] = getActAtAmplitude(wPAM, d, 0, kamp_intra);
[avAct_p, ciAct_p] = getActAtAmplitude(wPAM, d, 1, kamp_post);

avI   = flipud(avAct_i(:));   ciActI = flipud(ciAct_i);
avP   = flipud(avAct_p(:));   ciActP = flipud(ciAct_p);

%% 6. Side-by-side comparison table
roman = {'I','II','III','IV','V','VI','VII','VIII','IX','X'};
fprintf('\n=== Back-projected coefficients and mean activation ===\n');
fprintf('  (paper segment numbering: I = proximal  →  X = distal)\n\n');
fprintf('  %-5s  %20s  %30s  %20s  %30s\n', 'Seg', ...
        'coef intraop', 'activation intraop (%)', ...
        'coef postop',  'activation postop (%)');
fprintf('  %s\n', repmat('-', 1, 115));
for j = 1:10
    fprintf('  %-5s  %+7.4f [%+6.3f,%+6.3f]  %6.2f [%5.2f,%5.2f]          %+7.4f [%+6.3f,%+6.3f]  %6.2f [%5.2f,%5.2f]\n', ...
        roman{j}, ...
        btI(j), ciI(j,1), ciI(j,2), ...
        avI(j), ciActI(j,1), ciActI(j,2), ...
        btP(j), ciP(j,1), ciP(j,2), ...
        avP(j), ciActP(j,1), ciActP(j,2));
end

% Sanity: postop peak segments should reproduce paper values (VIII ≈ 0.21, IX ≈ 0.23)
tol = 0.01;
err_VIII = abs(btP(8) - 0.21);
err_IX   = abs(btP(9) - 0.23);
fprintf('\nSanity check (postop back-projection vs. paper):\n');
fprintf('  Seg VIII = %.3f  (paper 0.21,  |diff| = %.3f)\n', btP(8), err_VIII);
fprintf('  Seg IX   = %.3f  (paper 0.23,  |diff| = %.3f)\n', btP(9), err_IX);
if err_VIII > tol || err_IX > tol
    error(['supp_fig5: postop back-projected coefficients do not match main Fig 4 ', ...
           '(tolerance %.3f).  Aborting.'], tol);
end

%% 7. CSV output (long format, both conditions)
rows = cell(20, 1);
for j = 1:10
    rows{j}    = {roman{j}, 'intraop', btI(j), ciI(j,1), ciI(j,2), avI(j), ciActI(j,1), ciActI(j,2)};
    rows{j+10} = {roman{j}, 'postop',  btP(j), ciP(j,1), ciP(j,2), avP(j), ciActP(j,1), ciActP(j,2)};
end
stats = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'segment','condition','coefficient','coef_95CI_lower','coef_95CI_upper', ...
     'mean_activation_pct','activation_95CI_lower','activation_95CI_upper'});
writetable(stats, fullfile(outDir, 'supp_fig5_statistics.csv'));
disp(stats);

%% 8. Figure — intraop only, with y-axes matched to main Fig 4 (postop)
% Coefficient panel: symmetric y-limit from the max |postop CI| (round up to
% nearest 0.05) so bars in Supp Fig 5 sit inside the same axis as Fig 4.
vmax_coef = ceil(max(abs(ciP(:))) * 20) / 20;
vmax_act  = 30;   % matches archive call for main Fig 4 (plot_anatomical_mapping default)

[ax1, ax2] = plot_anatomical_mapping(btI, ciI, avI, ciActI, vmax_act);
ylim(ax1, [-vmax_coef, vmax_coef]);

% Update title to reflect the cohort and threshold used.
title(ax1, sprintf('Back-projected coefficients  (intraoperative cohort, cond = 0)'), ...
     'FontWeight', 'bold', 'FontSize', 13);
title(ax2, sprintf('Mean activation at %.1f mA  (intraoperative mean motor threshold)', kamp_intra), ...
     'FontWeight', 'bold', 'FontSize', 13);

% Panel labels a, b
text(ax1, -0.11, 1.08, 'a', 'Units','normalized', 'FontWeight','bold', ...
     'FontSize', 14, 'HorizontalAlignment','left', 'VerticalAlignment','bottom');
text(ax2, -0.11, 1.08, 'b', 'Units','normalized', 'FontWeight','bold', ...
     'FontSize', 14, 'HorizontalAlignment','left', 'VerticalAlignment','bottom');

fig = ancestor(ax1, 'figure');
set(fig, 'Name', 'Supp Fig 5 — anatomical mapping, intraoperative cohort');

exportgraphics(fig, fullfile(outDir, 'supp_fig5_anatomical_mapping_intraop.pdf'), ...
               'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'supp_fig5_anatomical_mapping_intraop.png'), ...
               'Resolution', 300);
% Editable MATLAB .fig so the figure can be re-opened and tweaked interactively.
savefig(fig, fullfile(outDir, 'supp_fig5_anatomical_mapping_intraop.fig'));

fprintf('\nOutputs written to: %s\n', outDir);
