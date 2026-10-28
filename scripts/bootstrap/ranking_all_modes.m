% ranking_all_modes.m  —  Contact-ranking accuracies of the primary model (Results 2.5, Fig. 3c)
%
% For each of the 22 postoperative leads, the eight accuracies reported in
% Results 2.5: lowest ("bottom") and highest ("top") observed motor threshold
% identified correctly, under the four grouping schemes of Fig. 3c (all eight
% contacts, contact level, directional contacts, directional within level),
% with 95% hemisphere-cluster bootstrap intervals (B = 5000), the analytic
% chance level (ties counted as correct, Methods 4.8) and the one-sided exact
% Poisson-binomial p-value. The computation is topBottomAccuracy_new on the
% canonical out-of-fold predictions of the primary model (train = 2,
% (cond|hemID), marginalised), i.e. identical to res_post in run_all.m.
%
% History: first run on 13 Oct 2026 as an ad-hoc MATLAB command (recovered
% from the session transcript during the Stage A audit, 28 Oct 2026); the
% computation is unchanged.
%
% Input : results/checkpoints/supp_ablation_preds_mre_shard2.mat (cell seg_PAM_postop)
% Output: results/checkpoints/supp_wpe_ranking_all_modes.mat   (table rk)
%
% Usage:  run setupPath; run scripts/bootstrap/ranking_all_modes

clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42,'twister'); set(0,'DefaultFigureVisible','off');
S = load(fullfile(ckDir, 'supp_ablation_preds_mre_shard2.mat'));
T = S.P.seg_PAM_postop.traj;
ov = table(); ov.hemID = categorical(T.hemID); ov.Contact = categorical(double(T.Contact));
ov.cond = T.cond; ov.ClinAny = T.obs; ov.yhat = T.pred;
rk = topBottomAccuracy_new(ov, '1', 1, 5000, 0.05);
fprintf('\n(cond|hemID), marginalised basis, postop, n=1, B=5000, alpha=0.05, hemID clusters\n');
fprintf('%-10s %-7s %6s  %7s %7s  %7s  %7s %7s  %9s %5s\n','contacts','mode','acc%','lo','hi','chance%','ch_lo','ch_hi','p','nUse');
for i=1:height(rk)
  fprintf('%-10s %-7s %6.1f  %7.1f %7.1f  %7.1f  %7.1f %7.1f  %9.2e %5d\n', rk.contactMode{i}, rk.mode{i}, ...
    rk.acc_pct(i), rk.acc_ci_lo(i), rk.acc_ci_hi(i), rk.chance_pct(i), rk.chance_ci_lo(i), rk.chance_ci_hi(i), rk.pval(i), rk.nUse(i));
end
save(fullfile(ckDir, 'supp_wpe_ranking_all_modes.mat'), 'rk');
fprintf('saved results/checkpoints/supp_wpe_ranking_all_modes.mat\n');
