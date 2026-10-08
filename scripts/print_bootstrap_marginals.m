% Reprint marginal bootstrap CIs from the saved results (the original run's
% console output was truncated by the shell wrapper). Percentile and BCa,
% recomputed from the stored replicate and jackknife arrays.
clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
S = load(fullfile(repoRoot, 'supp_ablation_bootstrap_results.mat'));
boot = S.boot; nmz = fieldnames(boot);
mn = {'AUC','COD','MAE'};
order = {'M0_amplitude','one_distance','seg_distance','one_vta','seg_vta', ...
         'one_field','seg_field','one_logfield','seg_logfield','one_PAM','seg_PAM'};
for coh = {'postop','intraop'}
    fprintf('\n================ %s ================\n', coh{1});
    for o = 1:numel(order)
        k = [order{o} '_' coh{1}];
        if ~isfield(boot, k), continue; end
        for m = 1:3
            if m > 1 && contains(k,'M0'), continue; end
            v = boot.(k).bs(:,m); v = v(~isnan(v));
            jk = boot.(k).jk(:,m); jk = jk(~isnan(jk));
            th = boot.(k).pt(m);
            lo = prctile(v, 2.5); hi = prctile(v, 97.5);
            z0 = norminv(max(min(mean(v < th), 1-1e-6), 1e-6));
            jb = mean(jk);
            den = 6*(sum((jb-jk).^2))^1.5; acc = 0;
            if den ~= 0, acc = sum((jb-jk).^3)/den; end
            za = norminv(0.025); zb = norminv(0.975);
            a1 = normcdf(z0 + (z0+za)/(1-acc*(z0+za)));
            a2 = normcdf(z0 + (z0+zb)/(1-acc*(z0+zb)));
            a1 = max(min(a1,0.999),0.001); a2 = max(min(a2,0.999),0.001);
            blo = prctile(v,100*min(a1,a2)); bhi = prctile(v,100*max(a1,a2));
            sc = 1; if m == 2, sc = 100; end
            fprintf('%-22s %-4s %8.3f  pct[%8.3f %8.3f]  BCa[%8.3f %8.3f]\n', ...
                order{o}, mn{m}, th*sc, lo*sc, hi*sc, blo*sc, bhi*sc);
        end
    end
end
