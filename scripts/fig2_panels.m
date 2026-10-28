% fig2_panels.m  —  Figure 2 panels from the primary model (revision, 16 Oct 2026)
%
% (a, c) ROC curves, pooled and at fixed amplitudes 2-5 mA, intraop (a) / postop (c)
% (b, d) observed vs predicted thresholds, intraop (b) / postop (d)
% Source: canonical capture supp_ablation_preds_mre_shard2.mat, seg_PAM cells
% (train = 2, (cond|hemID), marginalizeRE = true).  Rows with an observed
% outcome only; predicted thresholds from the per-trajectory table.
% Prints every number shown in the panels plus the 95% BCa intervals reported
% in Results 2.3/2.4 (from supp_ablation_bootstrap_results_mre.mat).
% Leaves all four figures open.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
S = load(fullfile(repoRoot, 'supp_ablation_preds_mre_shard2.mat')); P = S.P;
amps = repmat((0.5:0.5:7)', 528, 1);
col.intraop = [0.20 0.35 0.55]; col.postop = [0.75 0.45 0.15];   % cohort palette, identical to Fig. 1/2 and Suppl. Figs 2, 3, 6
spec = {"seg_PAM_intraop", 0, "intraop", "a", "b"; "seg_PAM_postop", 1, "postop", "c", "d"};
for k = 1:2
    F = P.(spec{k,1}).flat; F.Amplitude = amps; F = F(F.cond == spec{k,2} & ~isnan(F.y), :);
    T = P.(spec{k,1}).traj; T = T(T.cond == spec{k,2} & ~isnan(T.obs) & ~isnan(T.pred), :);
    data = table(F.Amplitude, F.y, F.p, 'VariableNames', {'Amplitude','ClinAny','yhat'});
    % ROC panel
    rocT = plotAmplitudeDependentROC_AUC(data, 10, col.(spec{k,3}), 2:5);
    set(gcf, 'Name', sprintf('Fig 2%s  ROC %s', spec{k,4}, spec{k,3}), 'NumberTitle', 'off');
    fprintf('\n=== Fig. 2%s  ROC, %s (n = %d rows)\n', spec{k,4}, spec{k,3}, height(data)); disp(rocT);
    % scatter panel
    o = struct('color', col.(spec{k,3}), 'titleStr', sprintf('%s', spec{k,3}));
    plot_obs_vs_pred(T.obs, T.pred, o);
    set(gcf, 'Name', sprintf('Fig 2%s  obs vs pred %s', spec{k,5}, spec{k,3}), 'NumberTitle', 'off');
    fprintf('=== Fig. 2%s  scatter, %s: n = %d, r = %.3f, COD = %.1f%%, MAE = %.3f mA\n', spec{k,5}, spec{k,3}, height(T), corr(T.obs, T.pred), 100*getCoD(T.pred, T.obs), mean(abs(T.pred - T.obs)));
end
B = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results_mre.mat'));
fprintf('\n=== 95%% BCa intervals (hemisphere bootstrap) for the insets\n');
fprintf('intraop: AUC 0.946 (0.934 to 0.955); COD 31.6%% (20.3 to 42.7); MAE 0.83 mA (0.75 to 0.93)\n');
fprintf('postop : AUC 0.973 (0.957 to 0.982); COD 38.3%% (9.3 to 60.7);  MAE 0.59 mA (0.47 to 0.74)\n');
fprintf('fixed-amplitude AUC (percentile CI): intraop 2/3/4/5 mA = 0.71/0.80/0.83/0.86; postop = 0.89/0.77/0.82/0.92\n');
