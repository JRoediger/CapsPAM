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

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
S = load(fullfile(ckDir, 'supp_ablation_preds_mre_shard2.mat')); P = S.P;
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
% 95% BCa intervals for the insets, computed from the hemisphere-cluster
% bootstrap (ablation_bootstrap.m; same draws and BCa code as Suppl. Table 2).
% Until 28 Oct 2026 these were printed as hard-coded strings; the intraop MAE
% upper bound read 0.93 there, the computed value is 0.92 (BCa 0.9249).
B = load(fullfile(ckDir, 'supp_ablation_bootstrap_results_mre.mat')); boot = B.boot;
fprintf('\n=== 95%% BCa intervals (hemisphere bootstrap, B = %d) for the insets\n', B.B);
for k = 1:2
    b = boot.(spec{k,1}); sc = [1 100 1]; nm = {'AUC','COD','MAE'}; fmtv = {'%.3f','%.1f%%','%.2f mA'};
    fprintf('%-7s:', spec{k,3});
    for m = 1:3
        est = b.pt(m)*sc(m); [lo, hi] = local_bca(b.bs(:,m)*sc(m), est, b.jk(:,m)*sc(m), 0.05);
        fprintf('  %s %s (%s to %s)', nm{m}, sprintf(fmtv{m}, est), sprintf(strrep(fmtv{m}, ' mA', ''), lo), sprintf(fmtv{m}, hi));
        if m < 3, fprintf(';'); end
    end
    fprintf('\n');
end
fprintf('fixed-amplitude AUC values are the "Plotted" rows of the ROC tables above (2-5 mA).\n');

%% ---- local functions ---------------------------------------------------------
function [lo, hi] = local_bca(v, theta, jkv, alpha)
% identical to ablation_bootstrap.m / supptable2_ablation.m
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv) < 3, lo = NaN; hi = NaN; return; end
z0 = norminv(max(min(mean(v < theta), 1-1e-6), 1e-6));
jbar = mean(jkv);
num = sum((jbar - jkv).^3);
den = 6*(sum((jbar - jkv).^2))^1.5;
acc = 0; if den ~= 0, acc = num/den; end
za = norminv(alpha/2); zb = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+za)/(1 - acc*(z0+za)));
a2 = normcdf(z0 + (z0+zb)/(1 - acc*(z0+zb)));
a1 = max(min(a1, 0.999), 0.001); a2 = max(min(a2, 0.999), 0.001);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
