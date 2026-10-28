% wpe_baserate_check.m
%
% WP-E, the decisive test for WPB_WPD_Analysis_Summary.md Section 3.8.
%
% THE QUESTION. The primary outcome construction codes every suprathreshold
% amplitude step as positive, giving a ~48-52% positive rate. The truncated
% construction keeps only the amplitude actually observed to cross, giving
% ~11-12%. Section 3.8 rejected "the construction yields a balanced dataset" as
% a stated rationale partly because it "risks inviting an unclosed follow-up
% question: does training on an inflated positive rate bias predicted
% probabilities upward relative to the true ~11-15% base rate? That is a
% legitimate calibration question WP-E ... is meant to settle".
%
% WHY supp_wpe_calibration.m DOES NOT ANSWER IT. There, each model is scored on
% its OWN rows: the truncated model predicts ~13-15% against a 12% base rate, and
% the full model predicts ~53% against a 52% base rate. Both are internally
% calibrated, which says nothing about the question -- the full model is being
% graded on a row population where 52% really are positive.
%
% THE RIGHT TEST. Take the FULL-trained model's out-of-fold predictions and score
% them only on the rows that SURVIVE truncation, i.e. the actually-observed
% amplitude steps. If training on an inflated positive rate pushes probabilities
% upward, mean(p) on that risk set will sit far above the ~12% observed there.
%
% Also checks seg_angle_intraop, whose Brier, mean p and calibration slope are
% identical to M0_amplitude_intraop in the calibration run -- consistent with the
% orientation feature being unavailable intraop so the model collapsed to
% amplitude only. Worth knowing before the angle rung is reported.
%
% Usage:  matlab -batch "run('scripts/wpe_baserate_check.m')"
% Saves:  supp_wpe_baserate_results.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)

%% ---- load the WP-D grid, UNFILTERED so row order is preserved -------------
W = struct();
for k = 1:2
    S = load(fullfile(ckDir, sprintf('supp_wpd_truncation_preds_shard%d.mat', k)));
    fn = fieldnames(S.P);
    for i = 1:numel(fn), W.(fn{i}) = S.P.(fn{i}); end
end

fprintf('=== row-population check (unfiltered flat tables) ===\n');
for coh = {'postop', 'intraop'}
    for re = {'fixed', 'condhem'}
        a = sprintf('full_%s_%s',  re{1}, coh{1});
        b = sprintf('trunc_%s_%s', re{1}, coh{1});
        Fa = W.(a).flat; Fb = W.(b).flat;
        fprintf('  %-26s n=%d   %-26s n=%d   same height: %d\n', ...
            a, height(Fa), b, height(Fb), height(Fa) == height(Fb));
    end
end

%% ---- the Section 3.8 test --------------------------------------------------
fprintf('\n=== Sec 3.8 test: FULL-trained predictions scored on the TRUNCATED risk set ===\n');
res = {};
for coh = {'postop', 'intraop'}
    wantCond = 1; if strcmp(coh{1}, 'intraop'), wantCond = 0; end
    for re = {'fixed', 'condhem'}
        Ffull  = W.(sprintf('full_%s_%s',  re{1}, coh{1})).flat;
        Ftrunc = W.(sprintf('trunc_%s_%s', re{1}, coh{1})).flat;
        assert(height(Ffull) == height(Ftrunc), 'row counts differ -- cannot pair');
        assert(isequal(Ffull.hemID, Ftrunc.hemID) && isequal(Ffull.Code, Ftrunc.Code), ...
            'row order differs between constructions -- cannot pair positionally');

        % the truncated risk set: rows the truncated construction still scores
        keep = Ffull.cond == wantCond & ~isnan(Ftrunc.y) & ~isnan(Ffull.p);
        yT = double(Ftrunc.y(keep));      % observed on the truncated risk set
        pF = Ffull.p(keep);               % FULL-trained prediction, same rows
        pT = Ftrunc.p(keep);              % truncated-trained prediction, same rows

        % for reference: the full model on its own (full) rows
        kf = Ffull.cond == wantCond & ~isnan(Ffull.y) & ~isnan(Ffull.p);
        fprintf('\n  %s / %s\n', coh{1}, re{1});
        fprintf('    full construction, own rows   : n=%4d  observed %5.1f%%  mean p %5.1f%%\n', ...
            sum(kf), 100*mean(Ffull.y(kf)), 100*mean(Ffull.p(kf)));
        fprintf('    truncated risk set, observed  : n=%4d  observed %5.1f%%\n', ...
            numel(yT), 100*mean(yT));
        fprintf('    FULL-trained p on that set    :         mean p %5.1f%%   -> CITL %+5.1f pp\n', ...
            100*mean(pF), 100*(mean(pF) - mean(yT)));
        fprintf('    TRUNC-trained p on that set   :         mean p %5.1f%%   -> CITL %+5.1f pp\n', ...
            100*mean(pT), 100*(mean(pT) - mean(yT)));
        fprintf('    Brier on that set: full-trained %.4f   trunc-trained %.4f\n', ...
            mean((pF - yT).^2), mean((pT - yT).^2));
        res = [res; {coh{1}, re{1}, numel(yT), mean(yT), mean(pF), mean(pT), ...
            mean(pF) - mean(yT), mean(pT) - mean(yT), ...
            mean((pF - yT).^2), mean((pT - yT).^2)}]; %#ok<AGROW>
    end
end
BR = cell2table(res, 'VariableNames', {'cohort','randeff','n','obs_rate', ...
    'meanp_fulltrained','meanp_trunctrained','citl_fulltrained','citl_trunctrained', ...
    'brier_fulltrained','brier_trunctrained'});

%% ---- seg_angle_intraop degeneracy check ------------------------------------
fprintf('\n=== seg_angle vs M0 check (WP-A cells) ===\n');
P = struct();
for k = 1:5
    f = fullfile(ckDir, sprintf('supp_ablation_preds_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
for coh = {'postop', 'intraop'}
    wantCond = 1; if strcmp(coh{1}, 'intraop'), wantCond = 0; end
    a = sprintf('seg_angle_%s', coh{1});
    b = sprintf('M0_amplitude_%s', coh{1});
    if ~isfield(P, a) || ~isfield(P, b), continue; end
    Fa = P.(a).flat; Fb = P.(b).flat;
    ka = Fa.cond == wantCond & ~isnan(Fa.y) & ~isnan(Fa.p);
    kb = Fb.cond == wantCond & ~isnan(Fb.y) & ~isnan(Fb.p);
    pa = Fa.p(ka); pb = Fb.p(kb);
    fprintf('  %s : n=%d vs %d', coh{1}, numel(pa), numel(pb));
    if numel(pa) == numel(pb)
        fprintf('   max|p_angle - p_M0| = %.3e   corr = %.6f', ...
            max(abs(pa - pb)), corr(pa, pb));
        if max(abs(pa - pb)) < 1e-9
            fprintf('   <== IDENTICAL: angle rung is degenerate here');
        end
    end
    fprintf('\n');
    if isfield(P.(a), 'fm'), fprintf('      seg_angle formula: %s\n', P.(a).fm); end
    if isfield(P.(b), 'fm'), fprintf('      M0 formula       : %s\n', P.(b).fm); end
end

save(fullfile(ckDir, 'supp_wpe_baserate_results.mat'), 'BR');
fprintf('\n==== saved supp_wpe_baserate_results.mat ====\n');
