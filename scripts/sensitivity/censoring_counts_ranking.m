% censoring_counts_ranking.m  —  R1-3 censoring sub-point (13 Oct 2026)
%
% Reviewer 1, comment 3: "Sites without contraction at the maximum amplitude,
% or tests stopped because of other adverse effects, should be clearly
% reported and handled as censored observations rather than simply excluded."
%
% This script reports, from the canonical capture of the primary model
% (supp_ablation_preds_mre_shard2.mat, cells seg_PAM_postop / seg_PAM_intraop,
% train=2, (cond|hemID), marginalizeRE=true):
%
%   1. Censoring counts per cohort: sites without contraction, split into
%      tested to 7 mA vs discontinued because of other side effects, plus the
%      number of amplitude steps censored (NaN) in the binary outcome.
%   2. The 331 vs 326 mechanism (R1-5): intraoperative sites with an observed
%      contraction whose fitted probability never crosses 0.5 within 0.5-7 mA
%      and therefore have no predicted threshold.
%   3. A censoring-aware concordance for the threshold analysis (Harrell's C,
%      right-censored observed thresholds), with and without censored sites.
%   4. A ranking sensitivity: topBottomAccuracy_new drops contacts with no
%      observed threshold (NaN) before ranking. Two censoring-aware variants
%      keep them: (B) ranked above every observed threshold, (C) placed at
%      their lower bound mA_max (first untested amplitude).
%
% Findings (13 Oct 2026):
%   Postop: 22 of 176 contacts without contraction — 6 reached 7 mA with no
%     side effect, 16 were discontinued because of other side effects
%     (dysarthria 10, general discomfort 4, diplopia 2) at 2-5.5 mA; 131 of
%     2,464 amplitude steps censored. Intraop: 21 of 352 sites without
%     contraction, all tested to 7 mA; 0 steps censored.
%   Harrell's C postop 0.696 (154 uncensored) -> 0.728 (176, censored kept);
%     intraop 0.733 (326) -> 0.757 (352).
%   Within-level directional ranking (lowest threshold): 86.4% under the
%     current exclusion (chance 43.6%); 77.3% under (B), 84.1% under (C),
%     chance 34.8% for both. 13 of 44 triplets contain a censored contact;
%     3 contain two, so after exclusion a single contact remains and is scored
%     correct by construction (chance = 1). Significance unchanged (p < 1e-8).
%
% Usage:  run setupPath; run scripts/supp_censoring_counts_ranking

clearvars; close all;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
S = load(fullfile(ckDir, 'supp_ablation_preds_mre_shard2.mat')); P = S.P;
amps = repmat((0.5:0.5:7)', 528, 1);   % flat rows come in fixed 14-row blocks, 0.5-7.0 mA

%% 1-3. Counts, 331 vs 326, Harrell's C
for spec = {{"seg_PAM_postop", 1, "postop"}, {"seg_PAM_intraop", 0, "intraop"}}
    nm = spec{1}{1}; cnd = spec{1}{2}; lab = spec{1}{3};
    T = P.(nm).traj; F = P.(nm).flat; F.Amplitude = amps;
    T = T(T.cond == cnd, :); F = F(F.cond == cnd, :);
    key = ceil((1:height(F))' / 14);
    lastTested = splitapply(@(a, c) max([a(~isnan(c)); 0]), F.Amplitude, F.y, key);
    nc   = isnan(T.obs);                 % no observed threshold (right-censored)
    cens = lastTested + 0.5;             % first untested step = mA_max; threshold >= cens
    cens(cens > 7) = 7;
    fprintf('\n===== %s: %d trajectories, %d with contraction, %d censored\n', lab, height(T), sum(~nc), sum(nc));
    fprintf('  censored & tested to 7 mA: %d; discontinued below 7 mA: %d\n', sum(nc & cens >= 6.99), sum(nc & cens < 6.99));
    fprintf('  amplitude steps censored (NaN) in binary outcome: %d of %d\n', sum(isnan(F.y)), height(F));
    fprintf('  contraction observed but no predicted crossing (pred NaN): %d\n', sum(~nc & isnan(T.pred)));
    pr = T.pred; pr(isnan(pr)) = 7.5;    % no crossing within range -> ranked above all finite predictions
    fprintf('  Harrell C uncensored only (n=%d): %.3f;  censored included (n=%d): %.3f\n', ...
        sum(~nc & ~isnan(T.pred)), harrellC(T.obs(~nc & ~isnan(T.pred)), cens(~nc & ~isnan(T.pred)), pr(~nc & ~isnan(T.pred))), ...
        height(T), harrellC(T.obs, cens, pr));
    if cnd == 1, Tpost = T; censPost = cens; ncPost = nc; end
end

%% 4. Ranking sensitivity (postop)
T = Tpost; T.ClinAny = T.obs; T.yhat = T.pred; T.Contact = categorical(T.Contact);
TB = T; TB.ClinAny(ncPost) = 100;            % (B) censored ranked above all observed thresholds
TC = T; TC.ClinAny(ncPost) = censPost(ncPost); % (C) censored placed at lower bound mA_max
rng(42, 'twister'); rA = topBottomAccuracy_new(T,  '1', 1, 5000, 0.05);
rng(42, 'twister'); rB = topBottomAccuracy_new(TB, '1', 1, 5000, 0.05);
rng(42, 'twister'); rC = topBottomAccuracy_new(TC, '1', 1, 5000, 0.05);
cmp = table(rA.contactMode, rA.mode, rA.acc_pct, rB.acc_pct, rC.acc_pct, rA.chance_pct, rB.chance_pct, rC.chance_pct, ...
    rA.acc_ci_lo, rA.acc_ci_hi, rB.acc_ci_lo, rB.acc_ci_hi, rC.acc_ci_lo, rC.acc_ci_hi, ...
    'VariableNames', {'grp','mode','A_drop','B_above','C_lowerbound','chanceA','chanceB','chanceC', ...
                      'A_lo','A_hi','B_lo','B_hi','C_lo','C_hi'});
fprintf('\n===== ranking accuracy (%%): A = drop censored (current code), B = censored above all, C = censored at mA_max\n');
disp(cmp);
D = T(ismember(double(string(T.Contact)), 2:7), :);
lvl = 2 + (double(string(D.Contact)) >= 5);
nNC = splitapply(@sum, isnan(D.ClinAny), findgroups(D.hemID, lvl));
fprintf('within-level triplets with 0/1/2 censored contacts: %d / %d / %d of %d\n', sum(nNC == 0), sum(nNC == 1), sum(nNC == 2), numel(nNC));
close all

save(fullfile(ckDir, 'supp_censoring_counts_ranking_results.mat'), 'cmp', 'rA', 'rB', 'rC', 'nNC');

function c = harrellC(obs, cens, pred)
% Harrell's concordance for right-censored thresholds: a pair is comparable
% when the member with the lower threshold has an observed (uncensored) one.
    t = obs; ev = ~isnan(obs); t(~ev) = cens(~ev);
    n = numel(t); conc = 0; comp = 0;
    for i = 1:n
        for j = 1:n
            if i ~= j && ev(i) && t(i) < t(j)
                comp = comp + 1;
                if pred(i) < pred(j), conc = conc + 1; elseif pred(i) == pred(j), conc = conc + 0.5; end
            end
        end
    end
    c = conc / comp;
end
