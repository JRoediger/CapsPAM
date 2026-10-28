% supp_contacts_tested_curve.m  —  How many contacts must be tested to find the
% one with the lowest (and, separately, the highest) motor threshold
% (postoperative leads), with and without the model.  (R2-2 / R2-8 support,
% 15 Oct 2026)
%
% For each grouping scheme used in Fig. 3c the contacts of a lead (or of a
% directional level) are tested in the order of the model's predicted
% threshold (lowest first for MODE 'lowest', highest first for 'highest').
% The y-axis gives the proportion of leads (or levels) in which the contact
% with the extreme observed threshold has been found after testing k
% contacts.  "Chance" is the analytic expectation for a random testing order,
% 1 - C(K-M,k)/C(K,k), averaged over leads, where K is the number of
% candidates and M the number of contacts tied at the extreme (same tie rule
% as topBottomAccuracy_new).  k = 1 reproduces the top-1 accuracies of
% Fig. 3c; k = K is 100% by construction.
%
% Source: canonical capture supp_ablation_preds_mre_shard2.mat, cell
% seg_PAM_postop (train = 2, (cond|hemID), marginalizeRE = true), contacts
% with an observed threshold only (as in the ranking analysis).
%
% Usage:  run setupPath; run scripts/supp_contacts_tested_curve

clearvars; close all;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
S = load(fullfile(repoRoot, 'supp_ablation_preds_mre_shard2.mat'));
T = S.P.seg_PAM_postop.traj; T = T(T.cond == 1 & ~isnan(T.obs), :);
c = double(string(T.Contact));
lvl = zeros(size(c)); lvl(c == 1) = 1; lvl(ismember(c, 2:4)) = 2; lvl(ismember(c, 5:7)) = 3; lvl(c == 8) = 4;

% level grouping: mean observed / predicted threshold per level (as in the ranking code)
G = findgroups(T.hemID, lvl);
hemL = splitapply(@(x) x(1), T.hemID, G); obsL = splitapply(@mean, T.obs, G); prL = splitapply(@mean, T.pred, G);

d = ismember(c, 2:7);
schemes = { ...
    'All contacts (8)',                 T.obs,    T.pred,    findgroups(T.hemID); ...
    'Directional contacts (6)',         T.obs(d), T.pred(d), findgroups(T.hemID(d)); ...
    'Electrode level (4)',              obsL,     prL,       findgroups(hemL); ...
    'Directional within level (3)',     T.obs(d), T.pred(d), findgroups(T.hemID(d), lvl(d))};

outDir = fullfile(repoRoot, 'results', 'supp_contacts_tested');
if ~exist(outDir, 'dir'), mkdir(outDir); end
blue = [0.165 0.47 0.84]; gray = [0.54 0.53 0.51];

for MODE = {'lowest', 'highest'}
    mode = MODE{1}; out = struct();
    figure('Color', 'w', 'Position', [100 100 900 700]);
    for s = 1:4
        nm = schemes{s,1}; o = schemes{s,2}; p = schemes{s,3}; g = schemes{s,4};
        nG = max(g); Kmax = max(splitapply(@numel, o, g));
        model = nan(nG, Kmax); chance = nan(nG, Kmax);
        for i = 1:nG
            r = g == i; oi = o(r); pi_ = p(r); K = numel(oi);
            if strcmp(mode, 'lowest'), ext = min(oi); [~, order] = sort(pi_, 'ascend');
            else,                      ext = max(oi); [~, order] = sort(pi_, 'descend'); end
            M = sum(oi == ext);
            found = cumsum(oi(order) == ext) > 0;      % extreme contact found after k tests
            for k = 1:Kmax
                kk = min(k, K);
                model(i, k) = found(kk);
                if (K - M) < kk, chance(i, k) = 1; else, chance(i, k) = 1 - nchoosek(K - M, kk) / nchoosek(K, kk); end
            end
        end
        mModel = 100 * mean(model, 1); mChance = 100 * mean(chance, 1);
        out.(matlab.lang.makeValidName(nm)) = table((1:Kmax)', mModel', mChance', ...
            'VariableNames', {'contactsTested', 'model_pct', 'chance_pct'});
        fprintf('\n[%s] %s (n = %d)\n', mode, nm, nG);
        fprintf('  contacts tested: %s\n', mat2str(1:Kmax));
        fprintf('  model  (%%):     %s\n', mat2str(round(mModel, 1)));
        fprintf('  chance (%%):     %s\n', mat2str(round(mChance, 1)));

        subplot(2, 2, s); hold on;
        plot(1:Kmax, mChance, '--', 'Color', gray, 'LineWidth', 1.5);
        plot(1:Kmax, mModel, '-o', 'Color', blue, 'LineWidth', 2, 'MarkerFaceColor', blue, 'MarkerSize', 6);
        xlim([0.8 Kmax + 0.2]); ylim([0 102]); xticks(1:Kmax); yticks(0:20:100);
        xlabel('Contacts tested'); ylabel(sprintf('%s-threshold contact identified (%%)', [upper(mode(1)) mode(2:end)]));
        title(sprintf('%s, n = %d', nm, nG), 'FontWeight', 'normal');
        grid on; set(gca, 'GridColor', [0.88 0.88 0.85], 'GridAlpha', 1, 'Box', 'off');
        if s == 1, legend({'Random order (chance)', 'Model-guided order'}, 'Location', 'southeast', 'Box', 'off'); end
    end
    sgtitle(sprintf('Postoperative leads: contacts tested until the %s-threshold contact is found', mode));
    exportgraphics(gcf, fullfile(outDir, ['contacts_tested_curve_' mode '.png']), 'Resolution', 150);
    save(fullfile(outDir, ['contacts_tested_curve_' mode '.mat']), 'out');
    fprintf('\nWrote %s\n', fullfile(outDir, ['contacts_tested_curve_' mode '.png']));
end
