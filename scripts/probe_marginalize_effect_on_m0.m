% probe_marginalize_effect_on_m0.m
%
% WP-A check of the WP-E marginalizeRE correction. The cross-chat note quoted
% the pooled-AUC shift as "up to 6.8e-3 for amplitude-only". WP-A reports M0's
% AUC to three decimals (0.938 postop / 0.904 intraop) and builds the
% PAM - M0 contrast on it, so a shift of that size is AT reporting precision,
% not below it. Measured here rather than assumed.
%
% Also verifies the claim that trajectory-level outputs are bit-identical
% across the toggle, on WP-A's own rungs rather than on the primary model.
%
% Writes nothing: the shipped supp_ablation_preds_shard*.mat must not be
% overwritten, since every WP-A number downstream was computed from them.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';
base = struct();
base.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
base.pamdata.CC=4; base.pamdata.Diam_load=2:10; base.pamdata.Diam_run=2:10;
base.pamdata.interp='linear';
base.threshintp=true; base.threshcorrect=true; base.ncomp=4;
base.SEtype={"Kapsel","(Kapsel)"}; base.truncate=false; base.useemg=false;
base.randomEffects='cond|hemID'; base.train=2;
base.n.intra=5054; base.n.post=2576;

% Mann-Whitney AUC: ranks must be taken over the COMBINED sample and then
% summed for the positives. Ranking the positive subset alone makes the
% numerator identically zero.
auc = @(y,p) ( sum(subsref(tiedrank(p), struct('type','()','subs',{{y==1}}))) ...
               - sum(y==1)*(sum(y==1)+1)/2 ) / ( sum(y==1)*sum(y==0) );

for testCond = [0 1]
    label = "postop"; if testCond==1, label = "intraop"; end
    wantCond = 1; if testCond==1, wantCond = 0; end
    res = struct();
    for mg = [false true]
        sL = base; sL.test = testCond; sL.applypca = true;
        sL.marginalizeRE = mg;
        sL.mdl.predictor = [{'Amplitude'}, ...
            arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];
        sL = definemdlfm(sL);
        [d, PAMload, ov] = loadpamdata(sL);
        [PAM, sL] = interpPAMdata(PAMload, sL);
        PAM = reshape(PAM, [], sL.pamdata.nrun)';
        wPAM = ApplyDiamWeightPAM(PAM, sL);

        sT = sL; sT.mdl.predictor = {'Amplitude'}; sT.applypca = false;
        sT.marginalizeRE = mg;
        sT = definemdlfm(sT);
        [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);

        F = dOut(dOut.cond==wantCond & ~isnan(dOut.ClinAny) & ~isnan(dOut.yhat), :);
        T = ovOut(ovOut.cond==wantCond & ~isnan(ovOut.ClinAny) & ~isnan(ovOut.yhat), :);
        key = 'off'; if mg, key = 'on'; end
        res.(key).auc  = auc(F.ClinAny, F.yhat);
        res.(key).thr  = T.yhat;
        res.(key).cod  = getCoD(T.yhat, T.ClinAny);
        res.(key).mae  = mean(abs(T.yhat - T.ClinAny));
        fprintf('M0 %-7s marginalizeRE=%-5s : AUC=%.6f  COD=%7.4f%%  MAE=%.6f  n=%d\n', ...
            label, string(mg), res.(key).auc, res.(key).cod*100, res.(key).mae, height(T));
    end
    dAUC = res.on.auc - res.off.auc;
    dThr = max(abs(res.on.thr - res.off.thr));
    fprintf('  --> dAUC = %+.3e   max |d threshold| = %.3e   dCOD = %+.3e   dMAE = %+.3e\n\n', ...
        dAUC, dThr, res.on.cod - res.off.cod, res.on.mae - res.off.mae);
end
fprintf('done\n');
