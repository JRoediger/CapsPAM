% ablation_pairwise_matrix.m  —  All pairwise paired contrasts of the ablation models
%
% For the ten model specifications of the ablation analysis (Methods 4.9) and
% both cohorts, computes every pairwise difference in AUC, COD and MAE from
% the SHARED hemisphere-cluster bootstrap draws of ablation_bootstrap.m
% (B = 5000), with BCa 95% intervals (acceleration from the stored
% leave-one-hemisphere-out jackknife). Positive = ROW model better; the MAE
% sign is flipped so that this holds for every metric; COD in percentage
% points. 45 pairs per metric and cohort, unadjusted.
%
% The ten-segment-PAM row of these matrices is what Fig. 4 (fig4_ablation.m)
% and Suppl. Table 2b (supptable2_ablation.m) show.
%
% History: first run on 14 Oct 2026 as an ad-hoc MATLAB command (recovered
% from the session transcript during the Stage A audit, 28 Oct 2026); the
% computation is unchanged.
%
% Input : results/checkpoints/supp_ablation_bootstrap_results_mre.mat
% Output: results/checkpoints/supp_ablation_pairwise_matrix.mat  (struct PW)
%
% Usage:  run setupPath; run scripts/bootstrap/ablation_pairwise_matrix

clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
S = load(fullfile(ckDir, 'supp_ablation_bootstrap_results_mre.mat')); boot = S.boot;

models = {'M0_amplitude','seg_angle','one_distance','one_vta','one_field','one_PAM', ...
          'seg_distance','seg_vta','seg_field','seg_PAM'};
labels = {'Amplitude only','Rotation','Whole distance','Whole VTA','Whole field','Whole PAM', ...
          'Ten-seg distance','Ten-seg VTA','Ten-seg field','Ten-seg PAM'};
metrics = {'AUC','COD','MAE'}; sgn = [1 1 -1]; scale = [1 100 1];
n = numel(models); PW = struct();
for coh = ["postop","intraop"]
  for m = 1:3
    D = nan(n); LO = nan(n); HI = nan(n); SIG = false(n);
    for i = 1:n, for j = 1:n
      if i==j, continue; end
      if m>1 && (i==1 || j==1), continue; end   % M0 has no COD/MAE
      a = boot.(sprintf('%s_%s',models{i},coh)); b = boot.(sprintf('%s_%s',models{j},coh));
      d  = sgn(m)*(a.pt(m)-b.pt(m))*scale(m);
      db = sgn(m)*(a.bs(:,m)-b.bs(:,m))*scale(m);
      dj = sgn(m)*(a.jk(:,m)-b.jk(:,m))*scale(m);
      [lo,hi] = local_bca(db,d,dj,0.05);
      D(i,j)=d; LO(i,j)=lo; HI(i,j)=hi; SIG(i,j)= lo*hi>0;
    end, end
    PW.(coh).(metrics{m}) = struct('delta',D,'lo',LO,'hi',HI,'sig',SIG);
    nPairs = sum(~isnan(triu(D,1)),'all'); nSig = sum(SIG & triu(true(n),1),'all');
    fprintf('\n===== %s  %s  (row minus column; positive = row better)  sig %d/%d pairs =====\n', upper(coh), metrics{m}, nSig, nPairs);
    fprintf('%-16s', ''); for j=1:n, fprintf('%7s', labels{j}(1:min(6,end))); end; fprintf('\n');
    for i = 1:n
      fprintf('%-16s', labels{i});
      for j = 1:n
        if isnan(D(i,j)), fprintf('%7s','.'); else
          s=' '; if SIG(i,j), s='*'; end
          if m==2, fprintf('%6.1f%s', D(i,j), s); else, fprintf('%6.3f%s', D(i,j), s); end
        end
      end
      fprintf('\n');
    end
  end
end
PW.models = models; PW.labels = labels;
PW.note = 'positive = row model better; MAE sign flipped; COD in points; unadjusted BCa 95%';
save(fullfile(ckDir, 'supp_ablation_pairwise_matrix.mat'), 'PW');
fprintf('\nsaved results/checkpoints/supp_ablation_pairwise_matrix.mat\n');

%% ---- local functions ---------------------------------------------------------
function [lo,hi] = local_bca(v, theta, jkv, alpha)
% identical to ablation_bootstrap.m
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv)<3, lo=NaN; hi=NaN; return; end
z0 = norminv(max(min(mean(v < theta),1-1e-6),1e-6));
jbar = mean(jkv); num = sum((jbar-jkv).^3); den = 6*(sum((jbar-jkv).^2))^1.5;
acc = 0; if den ~= 0, acc = num/den; end
za = norminv(alpha/2); zb = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+za)/(1-acc*(z0+za))); a2 = normcdf(z0 + (z0+zb)/(1-acc*(z0+zb)));
a1 = max(min(a1,.999),.001); a2 = max(min(a2,.999),.001);
lo = prctile(v,100*min(a1,a2)); hi = prctile(v,100*max(a1,a2));
end
