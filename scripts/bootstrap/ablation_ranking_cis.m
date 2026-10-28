% ablation_ranking_cis.m
%
% Contact-ranking accuracy with CIs for every POSTOP ablation cell, computed
% from the captured out-of-fold predictions so all rungs are scored by one
% code path.
%
% topBottomAccuracy_new's own bootstrap resamples hemID groups -- the same
% hemisphere-level clustering used for the AUC/COD/MAE bootstrap -- so these
% intervals are directly comparable. alpha=0.05 is passed explicitly because
% the function defaults to 0.10 (90% CI).
%
% The function needs ClinAny, Contact, cond, hemID, yhat; Level is derived
% internally from Contact. The captured tables carry all of these under
% different names (obs -> ClinAny, pred -> yhat).
%
% Note which rows are degenerate rather than informative: M0 (amplitude only)
% and, to a lesser extent, the whole-PLIC scalars predict a near-constant
% threshold for every contact on a lead, so their "ranking" is decided by
% tie-breaking order, not by the model.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');

P = struct();
for k = 1:5
    f = fullfile(ckDir, sprintf('supp_ablation_preds_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
cells = fieldnames(P);
post = cells(contains(cells, 'postop'));
fprintf('%d postop cells to score\n', numel(post));

rows = {};
for c = 1:numel(post)
    nm = post{c};
    T = P.(nm).traj;
    ov = table();
    ov.hemID   = categorical(T.hemID);
    ov.Contact = categorical(double(T.Contact));
    ov.ClinAny = T.obs;
    ov.yhat    = T.pred;
    ov.cond    = T.cond;
    try
        rk = topBottomAccuracy_new(ov, '1', 1, 5000, 0.05);
        close all;
        for mode = ["bottom","top"]
            r = rk(strcmp(rk.contactMode,'dir_level') & strcmp(rk.mode,mode), :);
            if isempty(r), continue; end
            rows = [rows; {nm, char(mode), r.acc_pct, r.acc_ci_lo, r.acc_ci_hi, ...
                           r.chance_pct, r.pval}]; %#ok<AGROW>
            fprintf('  %-26s dir_level/%-6s = %5.1f%% [%5.1f %5.1f]  chance %4.1f%%  p=%.3g\n', ...
                nm, mode, r.acc_pct, r.acc_ci_lo, r.acc_ci_hi, r.chance_pct, r.pval);
        end
    catch ME
        fprintf('  FAILED %s: %s\n', nm, ME.message);
    end
end
RANK = cell2table(rows, 'VariableNames', ...
    {'cell','mode','acc_pct','ci_lo','ci_hi','chance_pct','pval'});
save(fullfile(ckDir, 'supp_ablation_ranking_cis.mat'), 'RANK');
fprintf('\n==== ranking CIs complete ====\n');
