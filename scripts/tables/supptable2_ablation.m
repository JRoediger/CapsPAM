% supptable2_ablation.m  —  Supplementary table of the ablation analysis
%
% For every model specification and both cohorts:
%   absolute out-of-fold performance with hemisphere-cluster bootstrap 95% BCa
%   CI (AUC, COD %, MAE mA, Brier skill score), the within-level ranking
%   accuracy (postop only, lowest-threshold directional contact, bootstrap CI
%   from topBottomAccuracy_new), and the paired difference ten-segment PAM
%   minus model (same draws, BCa 95% CI) for AUC, COD, MAE and Brier skill
%   score.  MAE differences are reported as model minus PAM so that positive
%   favours PAM for every metric, matching supp_ablation_pairwise_matrix.
%
% Sources: supp_ablation_bootstrap_results_mre.mat (AUC/COD/MAE cells),
%          supp_wpe_brier_forest.mat (Brier / BSS cells),
%          supp_ablation_pairwise_matrix.mat (AUC/COD/MAE contrasts),
%          supp_ablation_ranking_cis.mat (ranking).
% Writes:  supptable2_ablation.csv (long format) and supptable2_ablation.mat.
%          build_supp_table_ablation.py (manuscript tooling, not in the repository) turns the CSV into
%          a Word table.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
S  = load(fullfile(ckDir, 'supp_ablation_bootstrap_results_mre.mat'));  bootA = S.boot;
F  = load(fullfile(ckDir, 'supp_wpe_brier_forest.mat'));                bootB = F.boot;
Mx = load(fullfile(ckDir, 'supp_ablation_pairwise_matrix.mat'));        PW = Mx.PW;
R  = load(fullfile(ckDir, 'supp_ablation_ranking_cis.mat'));            RANK = R.RANK;

models = { 'Amplitude only',            'M0_amplitude'; ...
           'Whole-PLIC distance',       'one_distance'; ...
           'Whole-PLIC VTA',            'one_vta'; ...
           'Whole-PLIC electric field', 'one_field'; ...
           'Whole-PLIC PAM',            'one_PAM'; ...
           'Rotation',                  'seg_angle'; ...
           'Ten-segment distance',      'seg_distance'; ...
           'Ten-segment VTA',           'seg_vta'; ...
           'Ten-segment electric field','seg_field'; ...
           'Ten-segment PAM',           'seg_PAM' };
cohorts = {'postop', 'intraop'};
iPAM = find(strcmp(PW.models, 'seg_PAM'));

rows = {};
for c = 1:2
    coh = cohorts{c};
    pam = matlab.lang.makeValidName(sprintf('seg_PAM_%s', coh));
    for i = 1:size(models, 1)
        stem = models{i,2};
        if strcmp(stem, 'seg_angle') && strcmp(coh, 'intraop'), continue; end   % undefined intraop
        cell_ = matlab.lang.makeValidName(sprintf('%s_%s', stem, coh));
        isM0 = strcmp(stem, 'M0_amplitude');
        % ---- absolute values: AUC, COD, MAE ------------------------------
        bA = bootA.(cell_);
        for k = 1:3
            name = {'AUC','COD','MAE'}; sc = [1 100 1];
            if isM0 && k > 1, continue; end
            est = bA.pt(k)*sc(k); [lo, hi] = local_bca(bA.bs(:,k)*sc(k), est, bA.jk(:,k)*sc(k), 0.05);
            if strcmp(stem, 'seg_PAM'), d = NaN; dlo = NaN; dhi = NaN;
            else
                ib = find(strcmp(PW.models, stem)); P = PW.(coh).(name{k});
                d = P.delta(iPAM, ib); dlo = P.lo(iPAM, ib); dhi = P.hi(iPAM, ib);
            end
            rows = [rows; {coh, models{i,1}, name{k}, est, lo, hi, d, dlo, dhi}]; %#ok<AGROW>
        end
        % ---- Brier skill score (index 2 in the Brier boot) ---------------
        if ~isM0 || true
            bB = bootB.(cell_);
            est = bB.pt(2); [lo, hi] = local_bca(bB.bs(:,2), est, bB.jk(:,2), 0.05);
            if strcmp(stem, 'seg_PAM'), d = NaN; dlo = NaN; dhi = NaN;
            else
                bP = bootB.(pam);
                d = bP.pt(2) - bB.pt(2);
                [dlo, dhi] = local_bca(bP.bs(:,2) - bB.bs(:,2), d, bP.jk(:,2) - bB.jk(:,2), 0.05);
            end
            rows = [rows; {coh, models{i,1}, 'BSS', est, lo, hi, d, dlo, dhi}]; %#ok<AGROW>
        end
        % ---- within-level ranking (postop only, no paired contrast) ------
        if strcmp(coh, 'postop') && ~isM0
            q = RANK(strcmp(RANK.cell, cell_) & strcmp(RANK.mode, 'bottom'), :);
            if ~isempty(q)
                rows = [rows; {coh, models{i,1}, 'Ranking', q.acc_pct, q.ci_lo, q.ci_hi, NaN, NaN, NaN}]; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'cohort','model','metric','est','lo','hi','delta','dlo','dhi'});
writetable(T, fullfile(repoRoot, 'results', 'supptable2_ablation', 'supptable2_ablation.csv'));
save(fullfile(repoRoot, 'results', 'supptable2_ablation', 'supptable2_ablation.mat'), 'T');
disp(T);
fprintf('\n==== %d rows written to supptable2_ablation.csv ====\n', height(T));

%% ---- local functions ---------------------------------------------------------
function [lo, hi] = local_bca(v, theta, jkv, alpha)
% identical to ablation_bootstrap.m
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
