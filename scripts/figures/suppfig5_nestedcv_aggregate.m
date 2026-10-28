% suppfig5_nestedcv_aggregate.m — assemble the nested-CV estimate from the
% per-fold selections written by suppfig5_nestedcv.m, and compare it with the
% fixed k=4 model using the SAME metric code as the paper.
%
% For each held-out patient p, the inner loop selected k*(p). The nested
% prediction for p is "fit on the other 41 patients with k*(p), predict p" --
% which is exactly what run_looAnalysis's own LOOCV computes for p when run on
% all 42 patients at ncomp = k*(p). So one full LOOCV per DISTINCT k* yields
% every outer prediction; patient p's rows are then taken from the run at
% k*(p). If all folds select the same k, the nested estimate is identical to
% the fixed-k estimate by construction -- that is the finding, not a shortcut.
%
% Metrics come from mdl_stats and topBottomAccuracy_new on the assembled
% tables, so they are computed exactly as in run_all.m. topBottomAccuracy_new's
% own 5000-draw hemID bootstrap runs once here, on the final assembled result.

clearvars -except RESDIR; close all; clc;
set(0, 'DefaultFigureVisible', 'off');
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');
% RESDIR selects which nested run to aggregate (default: the varmin/1% run).
if ~exist('RESDIR', 'var'), RESDIR = fullfile(repoRoot, 'results', 'suppfig5_nestedcv'); end
inDir = RESDIR;
fprintf('aggregating %s\n', inDir);

%% Collect per-fold selections
F = dir(fullfile(inDir, 'fold*.mat'));
assert(~isempty(F), 'no fold files in %s', inDir);
sel = table();
for i = 1:numel(F)
    S = load(fullfile(inDir, F(i).name)); r = S.result;
    sel = [sel; table(r.fold, string(r.outerPat), r.isPostOuter, r.kmax, r.kStar, ...
        max(r.innerR2), r.fold_sec/60, 'VariableNames', ...
        {'fold','patient','isPostop','kmax','kStar','innerR2best','min'})]; %#ok<AGROW>
end
sel = sortrows(sel, 'fold');
fprintf('%d of 42 folds present\n', height(sel));
if height(sel) < 42, warning('aggregate: incomplete -- %d folds missing', 42 - height(sel)); end
fprintf('\nadmissible kmax by fold: %s\n', mat2str(unique(sel.kmax)'));
fprintf('selected k* distribution:\n'); tabulate(sel.kStar);
fprintf('mean fold time %.1f min, total %.1f h\n', mean(sel.min), sum(sel.min)/60);

%% Primary settings (explicit)
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
base.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
base.pamdata.CC=4; base.pamdata.Diam_load=2:10; base.pamdata.Diam_run=2:10; base.pamdata.interp='linear';
base.threshintp=true; base.threshcorrect=true; base.applypca=true; base.ncomp=4;
base.SEtype={"Kapsel","(Kapsel)"}; base.useemg=false; base.train=2; base.truncate=false;
base.randomEffects='cond|hemID'; base.marginalizeRE=true;
base.n.intra=5054; base.n.post=2576;
base.mdl.predictor=[{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];

sP = definemdlfm(setfield(base,'test',0)); %#ok<SFLD>
[dP, LP, ovP] = loadpamdata(sP); [A,sP] = interpPAMdata(LP,sP);
wP = ApplyDiamWeightPAM(reshape(A,[],sP.pamdata.nrun)',sP);
sI = definemdlfm(setfield(base,'test',1)); %#ok<SFLD>
[dI, LI, ovI] = loadpamdata(sI); [A,sI] = interpPAMdata(LI,sI);
wI = ApplyDiamWeightPAM(reshape(A,[],sI.pamdata.nrun)',sI);

%% One full LOOCV per distinct k* (always include 4, the fixed reference)
ks = unique([sel.kStar; 4])';
runs = struct();
for k = ks
    sp = sP; sp.ncomp=k; sp=definemdlfm(sp);
    si = sI; si.ncomp=k; si=definemdlfm(si);
    rng(42,'twister'); [dpo, opo] = run_looAnalysis(dP, ovP, sp, wP);
    rng(42,'twister'); [dio, oio] = run_looAnalysis(dI, ovI, si, wI);
    runs(k).dP = dpo; runs(k).ovP = opo; runs(k).dI = dio; runs(k).ovI = oio;
    fprintf('full LOOCV at k=%d done\n', k);
end

%% Assemble nested tables: patient p's prediction columns from the run at k*(p)
predColsOv = {'yhat','yhatRaw','yhatlCI','yhatuCI','amppred','introppred'};
predColsD  = {'yhat','yhatlCI','yhatuCI'};
nP = runs(4).dP; nOvP = runs(4).ovP; nI = runs(4).dI; nOvI = runs(4).ovI;   % start from k=4 copy
for i = 1:height(sel)
    k = sel.kStar(i); p = categorical(sel.patient(i));
    if k == 4, continue; end
    mP = nP.Code==p; mOvP = nOvP.Code==p; mI = nI.Code==p; mOvI = nOvI.Code==p;
    for c = predColsD
        nP.(c{1})(mP) = runs(k).dP.(c{1})(mP);   nI.(c{1})(mI) = runs(k).dI.(c{1})(mI);
    end
    for c = predColsOv
        nOvP.(c{1})(mOvP) = runs(k).ovP.(c{1})(mOvP);   nOvI.(c{1})(mOvI) = runs(k).ovI.(c{1})(mOvI);
    end
end

%% Metrics, identical code path to run_all.m
[stN_post, ~, nOvP]  = mdl_stats(nP, nOvP, sP);
[stN_intra, ~, nOvI] = mdl_stats(nI, nOvI, sI);
rkN = topBottomAccuracy_new(nOvP, '1', 1, 5000, 0.05);
[st4_post, ~, ov4P]  = mdl_stats(runs(4).dP, runs(4).ovP, sP);
[st4_intra, ~, ~]    = mdl_stats(runs(4).dI, runs(4).ovI, sI);
rk4 = topBottomAccuracy_new(ov4P, '1', 1, 5000, 0.05);
dl = @(R) R(R.contactMode=="dir_level" & R.mode=="bottom", :);

fprintf('\n%-28s %-10s %-10s %-10s %-10s %-10s %-10s\n', ...
    'model','AUC post','COD post','MAE post','AUC intra','COD intra','MAE intra');
fprintf('%-28s %-10.3f %-10.1f %-10.3f %-10.3f %-10.1f %-10.3f\n', 'fixed k=4 (primary)', ...
    st4_post.AUC, 100*st4_post.R2, st4_post.MAE, st4_intra.AUC, 100*st4_intra.R2, st4_intra.MAE);
fprintf('%-28s %-10.3f %-10.1f %-10.3f %-10.3f %-10.1f %-10.3f\n', 'nested selection', ...
    stN_post.AUC, 100*stN_post.R2, stN_post.MAE, stN_intra.AUC, 100*stN_intra.R2, stN_intra.MAE);
d4 = dl(rk4); dN = dl(rkN);
fprintf('\nwithin-level ranking (dir_level/bottom): fixed %.1f%% [%.1f %.1f]  |  nested %.1f%% [%.1f %.1f]\n', ...
    d4.acc_pct, d4.acc_ci_lo, d4.acc_ci_hi, dN.acc_pct, dN.acc_ci_lo, dN.acc_ci_hi);

save(fullfile(inDir, 'aggregate.mat'), 'sel', 'stN_post', 'stN_intra', 'rkN', ...
    'st4_post', 'st4_intra', 'rk4', 'ks');
writetable(sel, fullfile(inDir, 'fold_selections.csv'));
fprintf('\nsaved aggregate.mat and fold_selections.csv -> %s\n', inDir);
