% wpe_marginalize_capture.m
%
% WP-E -- capture out-of-fold predictions with settings.marginalizeRE toggled
% OFF and ON, so the calibration effect can be measured and the invariance
% claims can be VERIFIED rather than asserted.
%
% WHY. run_looAnalysis predicts with 'Conditional', false, which evaluates the
% random effects at zero rather than averaging over them. Under a logit link
% that pushes probabilities away from 0.5 and depresses the calibration slope
% below 1 even for a correctly specified model. settings.marginalizeRE = true
% integrates over the fitted (cond|hemID) covariance by Gauss-Hermite
% quadrature instead, which is also the correct predictive quantity for a new
% patient whose electrode-specific deviation is unknowable.
%
% CLAIMS THIS SCRIPT CHECKS (printed at the end, all must hold):
%   1. Trajectory-level threshold predictions are IDENTICAL across the toggle.
%      Thresholds are read at exactly p = 0.5, a fixed point of the transform,
%      and getinterpresults recomputes the crossing from the fixed-effect
%      coefficients anyway.
%   2. COD and MAE are identical (they are functions of the thresholds).
%   3. Brier and the calibration slope DO change -- that is the point.
%
% AUC IS NOT EXACTLY INVARIANT, and this script is how that was found. The
% transform is strictly increasing in the linear predictor, so it preserves
% ordering WITHIN a fold (checked separately: Spearman 1.000000000000 for
% every held-out patient). But each LOOCV fold fits its own random-effects
% covariance and therefore applies a slightly different transform, so pooling
% the folds can reorder rows across them. The shift is small -- 4.8e-4 for
% PAM postop, 2.6e-4 PAM intraop, 4.6e-4 M0 intraop, and 6.8e-3 for M0
% postop, which has only a handful of distinct predicted values so ties
% dominate -- but it is not zero, and the first version of this header
% claimed it would be.
%
% Cells: {seg_PAM, M0_amplitude} x {postop, intraop} x {RE=0, marginalised}.
% Everything else follows the hub conventions: train=2 pooled, (cond|hemID),
% SPM heterogeneous, non-truncated, PCA ncomp=4.
%
% Usage:  matlab -batch "run('scripts/wpe_marginalize_capture.m')"
% Saves:  supp_wpe_marginalize_preds.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
set(0, 'DefaultFigureVisible', 'off');

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m

%% ---- base configuration (hub conventions) ---------------------------------
base = struct();
base.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4;
base.pamdata.Diam_load = 2:10; base.pamdata.Diam_run = 2:10;
base.pamdata.interp = 'linear';
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.truncate = false; base.useemg = false;
base.randomEffects = 'cond|hemID';
base.train = 2;
base.n.intra = 5054; base.n.post = 2576;
base.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% ---- load the PAM data once ------------------------------------------------
sL = definemdlfm(setfield(base, 'test', 0)); %#ok<SFLD>
[d, PAMload, ov] = loadpamdata(sL);
[PAM, sL] = interpPAMdata(PAMload, sL);
PAM = reshape(PAM, [], sL.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, sL);
fprintf('loaded: %d flat rows, %d trajectories\n', height(d), height(ov));

%% ---- run the grid ----------------------------------------------------------
P = struct();
specs = {'seg_PAM', true; 'M0_amplitude', false};
for s = 1:size(specs, 1)
    nm = specs{s, 1}; usePca = specs{s, 2};
    for testCond = [0 1]
        label = 'postop'; if testCond == 1, label = 'intraop'; end
        for marg = [false true]
            tag = 're0'; if marg, tag = 'marg'; end
            sT = base;
            sT.test = testCond;
            sT.applypca = usePca;
            sT.marginalizeRE = marg;
            if usePca
                sT.mdl.predictor = [{'Amplitude'}, ...
                    arrayfun(@(i) sprintf('f_%d', i), 1:10, 'UniformOutput', false)];
            else
                sT.mdl.predictor = {'Amplitude'};
            end
            sT = definemdlfm(sT);

            t0 = tic;
            [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);
            key = matlab.lang.makeValidName(sprintf('%s_%s_%s', nm, label, tag));
            P.(key).fm   = sT.fm;
            P.(key).marg = marg;
            P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), ...
                double(ovOut.cond), string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
            P.(key).flat = table(string(dOut.Code), string(dOut.hemID), ...
                double(dOut.cond), dOut.ClinAny, dOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','y','p'});
            fprintf('  captured %-32s in %.0f s\n', key, toc(t0));
            save(fullfile(ckDir, 'supp_wpe_marginalize_preds.mat'), 'P', '-v7.3');
        end
    end
end

%% ---- verify the invariance claims -----------------------------------------
fprintf('\n============ INVARIANCE CHECKS ============\n');
fprintf('%-26s %12s %12s %12s %12s %12s\n', ...
    'cell', 'max|dThresh|', 'dAUC', 'dCOD', 'dMAE', 'dBrier');
for s = 1:size(specs, 1)
    nm = specs{s, 1};
    for lab = {'postop', 'intraop'}
        wantCond = 1; if strcmp(lab{1}, 'intraop'), wantCond = 0; end
        a = matlab.lang.makeValidName(sprintf('%s_%s_re0',  nm, lab{1}));
        b = matlab.lang.makeValidName(sprintf('%s_%s_marg', nm, lab{1}));
        if ~isfield(P, a) || ~isfield(P, b), continue; end

        Ta = P.(a).traj; Tb = P.(b).traj;
        ka = Ta.cond == wantCond & ~isnan(Ta.obs) & ~isnan(Ta.pred);
        dThresh = max(abs(Ta.pred(ka) - Tb.pred(ka)));
        dCOD = getCoD(Ta.pred(ka), Ta.obs(ka)) - getCoD(Tb.pred(ka), Tb.obs(ka));
        dMAE = mean(abs(Ta.pred(ka) - Ta.obs(ka))) - mean(abs(Tb.pred(ka) - Tb.obs(ka)));

        Fa = P.(a).flat; Fb = P.(b).flat;
        kf = Fa.cond == wantCond & ~isnan(Fa.y) & ~isnan(Fa.p);
        ya = double(Fa.y(kf));
        dAUC   = local_auc(ya, Fa.p(kf)) - local_auc(ya, Fb.p(kf));
        dBrier = mean((Fa.p(kf) - ya).^2) - mean((Fb.p(kf) - ya).^2);

        fprintf('%-26s %12.3e %12.3e %12.3e %12.3e %12.5f\n', ...
            sprintf('%s_%s', nm, lab{1}), dThresh, dAUC, dCOD, dMAE, dBrier);
    end
end

%% ---- what actually changed: calibration ------------------------------------
fprintf('\n============ CALIBRATION, RE=0 vs MARGINALISED ============\n');
fprintf('%-26s %-6s %9s %9s %9s %9s\n', 'cell', 'pred', 'Brier', 'cal_slope', 'cal_int', 'CITL_pp');
for s = 1:size(specs, 1)
    nm = specs{s, 1};
    for lab = {'postop', 'intraop'}
        wantCond = 1; if strcmp(lab{1}, 'intraop'), wantCond = 0; end
        for tg = {'re0', 'marg'}
            key = matlab.lang.makeValidName(sprintf('%s_%s_%s', nm, lab{1}, tg{1}));
            if ~isfield(P, key), continue; end
            F = P.(key).flat;
            k = F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p);
            y = double(F.y(k)); p = F.p(k);
            m = local_cal(y, p);
            fprintf('%-26s %-6s %9.4f %9.3f %9.3f %9.1f\n', ...
                sprintf('%s_%s', nm, lab{1}), tg{1}, m(1), m(2), m(3), 100*m(4));
        end
    end
end

fprintf('\n==== saved supp_wpe_marginalize_preds.mat ====\n');

%% ---- local functions (must sit at the end of a MATLAB script) -------------
function a = local_auc(y, p)
np = sum(y == 1); nn = sum(y == 0);
if np == 0 || nn == 0, a = NaN; return; end
r = tiedrank(p);
a = (sum(r(y == 1)) - np*(np+1)/2) / (np*nn);
end

function v = local_cal(y, p)
eps0 = 1e-6;
pc = min(max(p, eps0), 1 - eps0);
lp = log(pc ./ (1 - pc));
v = nan(1, 4);
v(1) = mean((p - y).^2);
v(4) = mean(p) - mean(y);
wrn = warning('off', 'all');
try
    g = fitglm(lp, y, 'linear', 'Distribution', 'binomial', 'Link', 'logit');
    v(2) = g.Coefficients.Estimate(2);
    v(3) = g.Coefficients.Estimate(1);
catch
end
warning(wrn);
end
