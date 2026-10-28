% suppfig5_nestedcv.m — nested cross-validation of the PCA component-count
% selection (R1-2, WP-C).
%
% R1-2: "repeat the analysis if the outer test patients influenced component
% selection". They did -- the published k=4 was read off pooled out-of-fold R2
% computed on the same patients whose performance is reported. This script
% re-applies the published retention rule INSIDE each outer fold, so the
% selection never sees the held-out patient.
%
% THE RULE BEING VALIDATED (the two-part rule stated in Suppl. Fig. 5):
%   (i)  admissibility -- a component is considered only if it carries at least
%        VARMIN (default 1%) of the variance in segment activation. Computed
%        from the PCA of the inner-training rows: outcome-free, and refit per
%        fold exactly as applypcaonpam does inside the LOOCV pipeline.
%   (ii) selection -- among admissible k, retain the k maximising pooled
%        out-of-fold R2 (COD) of trajectory thresholds across both cohorts,
%        the published criterion.
% A sequential "stop when the gain turns negative" rule is deliberately NOT
% used: the pooled curve dips at k=3 and such a rule would stop at k=2.
%
% DESIGN
%   Outer: leave-one-PATIENT-out (42 folds). The outer patient is removed
%          ENTIRELY, both conditions, all rows -- the postop cohort is a subset
%          of the intraop cohort, so removing only postop rows would leak that
%          patient's intraop data. One patient per fold keeps the 11-patient
%          postop cohort at >= 10 in every inner set (grouped k-fold does not:
%          the saved stepwise folds hold out 0..5 postop patients).
%   Inner: leave-one-patient-out over the remaining 41, for each admissible k.
%
% NOT done here: bootstrapping (none exists in the LOOCV path), PCA
% back-projection (run_all.m only), mdl_stats. Outer predictions are assembled
% afterwards by suppfig5_nestedcv_aggregate.m from <=4 full LOOCVs, one per
% distinct selected k, since run_looAnalysis's own LOOCV already computes
% "fit on the other 41, predict this one" for every patient.
%
% Usage (two shards saturate the 8 physical cores; ~4 cores per process):
%   matlab -batch "FOLDS=1:21;  run('scripts/suppfig5_nestedcv.m')"
%   matlab -batch "FOLDS=22:42; run('scripts/suppfig5_nestedcv.m')"
% One fold costs the inner sweep over admissible k (~13 min for k=1..4).

clearvars -except FOLDS VARMIN RULE CUMMAX RESDIR; close all; clc;
set(0, 'DefaultFigureVisible', 'off');
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

% Admissibility rule (part (i)), applied to the inner-training PCA per fold:
%   RULE='varmin' : component j admissible iff its share >= VARMIN %   (default; k<=4)
%   RULE='cummax' : components 1..k admissible iff cumulative share of
%                   those k <= CUMMAX %                                   (99% -> k<=5)
% Results go to results/suppfig5_nestedcv (varmin) or ..._cum<CUMMAX>
% (cummax) unless RESDIR overrides, so the two runs never overwrite.
if ~exist('FOLDS', 'var'),  FOLDS  = 1:42;     end
if ~exist('RULE', 'var'),   RULE   = 'varmin'; end
if ~exist('VARMIN', 'var'), VARMIN = 1;        end
if ~exist('CUMMAX', 'var'), CUMMAX = 99;       end
if ~exist('RESDIR', 'var')
    switch RULE
        case 'varmin', RESDIR = fullfile(repoRoot, 'results', 'suppfig5_nestedcv');
        case 'cummax', RESDIR = fullfile(repoRoot, 'results', sprintf('suppfig5_nestedcv_cum%g', CUMMAX));
        otherwise, error('unknown RULE %s', RULE);
    end
end
outDir = RESDIR;
if ~isfolder(outDir), mkdir(outDir); end
fprintf('admissibility RULE = %s (VARMIN=%g, CUMMAX=%g) -> %s\n', RULE, VARMIN, CUMMAX, outDir);

%% Primary model settings (run_all.m), stated explicitly rather than by default
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
base.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4; base.pamdata.Diam_load = 2:10; base.pamdata.Diam_run = 2:10;
base.pamdata.interp = 'linear';
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.useemg = false; base.train = 2;
base.truncate = false;
base.randomEffects = 'cond|hemID';
base.marginalizeRE = true;          % irrelevant to COD (p=0.5 fixed point); set for consistency
base.n.intra = 5054; base.n.post = 2576;
base.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% Load both cohort paths once per shard
sP = definemdlfm(setfield(base, 'test', 0)); %#ok<SFLD>
[dP, LP, ovP] = loadpamdata(sP);  [A, sP] = interpPAMdata(LP, sP);
wP = ApplyDiamWeightPAM(reshape(A, [], sP.pamdata.nrun)', sP);
sI = definemdlfm(setfield(base, 'test', 1)); %#ok<SFLD>
[dI, LI, ovI] = loadpamdata(sI);  [A, sI] = interpPAMdata(LI, sI);
wI = ApplyDiamWeightPAM(reshape(A, [], sI.pamdata.nrun)', sI);

pats     = unique(ovP.Code);
postPats = unique(ovP.Code(ovP.cond == 1));
assert(all(FOLDS >= 1 & FOLDS <= numel(pats)), 'FOLDS out of range 1..%d', numel(pats));
fprintf('shard FOLDS = %s | %d patients, %d postop\n', mat2str(FOLDS), numel(pats), numel(postPats));

%% Outer loop
for f = FOLDS
    outFile = fullfile(outDir, sprintf('fold%02d.mat', f));
    if isfile(outFile), fprintf('fold %02d exists, skipping\n', f); continue; end
    tF = tic;
    outerPat = pats(f);
    isPostOuter = ismember(outerPat, postPats);

    kD_P = ~ismember(dP.Code, outerPat); kO_P = ~ismember(ovP.Code, outerPat);
    kD_I = ~ismember(dI.Code, outerPat); kO_I = ~ismember(ovI.Code, outerPat);
    dP_in = dP(kD_P,:); ovP_in = ovP(kO_P,:); wP_in = wP(kD_P,:);
    dI_in = dI(kD_I,:); ovI_in = ovI(kO_I,:); wI_in = wI(kD_I,:);

    % (i) admissibility from the INNER-training PCA -- outcome-free
    [~, ~, ~, ~, explIn] = pca(wP_in);
    switch RULE
        case 'varmin', kmax = sum(explIn >= VARMIN);
        case 'cummax', kmax = sum(cumsum(explIn) <= CUMMAX);
    end
    KVALS = 1:kmax;
    fprintf('\n--- OUTER %02d/%d  %s  postop=%d | inner postop left: %d | admissible k = 1..%d (PC%d = %.2f%%, PC%d = %.2f%%)\n', ...
        f, numel(pats), string(outerPat), isPostOuter, numel(postPats) - double(isPostOuter), ...
        kmax, kmax, explIn(kmax), kmax+1, explIn(min(kmax+1, end)));

    % (ii) inner LOOCV sweep over admissible k, pooled out-of-fold COD
    R2in = nan(1, numel(KVALS)); tsec = nan(1, numel(KVALS));
    for i = 1:numel(KVALS)
        k = KVALS(i); t0 = tic;
        sp = sP; sp.ncomp = k; sp = definemdlfm(sp);
        si = sI; si.ncomp = k; si = definemdlfm(si);
        rng(42, 'twister'); [~, op] = run_looAnalysis(dP_in, ovP_in, sp, wP_in);
        rng(42, 'twister'); [~, oi] = run_looAnalysis(dI_in, ovI_in, si, wI_in);
        yh = [op.yhat; oi.yhat]; yy = [op.ClinAny; oi.ClinAny];
        m = ~isnan(yh) & ~isnan(yy);
        R2in(i) = getCoD(yh(m), yy(m));
        tsec(i) = toc(t0);
        fprintf('    k=%d  inner pooled R2 = %6.2f%%   [%.0fs]\n', k, 100*R2in(i), tsec(i));
    end
    [~, bi] = max(R2in); kStar = KVALS(bi);
    fprintf('    SELECTED k* = %d   (fold %.1f min)\n', kStar, toc(tF)/60);

    result = struct('fold', f, 'outerPat', string(outerPat), 'isPostOuter', isPostOuter, ...
        'RULE', RULE, 'VARMIN', VARMIN, 'CUMMAX', CUMMAX, ...
        'explInner', explIn(:)', 'kmax', kmax, 'KVALS', KVALS, ...
        'innerR2', R2in, 'tsec', tsec, 'kStar', kStar, 'fold_sec', toc(tF));
    save(outFile, 'result');
end
fprintf('\n==== shard complete: %s ====\n', mat2str(FOLDS));
