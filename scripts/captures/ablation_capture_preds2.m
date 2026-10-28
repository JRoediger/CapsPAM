% ablation_capture_preds2.m
%
% Second capture pass, adding the cells the first pass did not cover:
%
%   SHARD 4 : angle-only rung (R2-3 names orientation explicitly) + PAM on
%             HOMOGENEOUS tissue conductivity
%   SHARD 5 : VTA / mean field / log field on HOMOGENEOUS fields
%
% WHY: the first pass (ablation_capture_preds.m) used SPM heterogeneous
% throughout -- SPM fiber_max checkpoints and the published '_comb_' PAM --
% so the heterogeneous-vs-homogeneous question has point estimates but no
% paired intervals. Capturing the homogeneous counterparts here lets the
% bootstrap compute that contrast on shared draws.
%
% The angle rung uses the masked-angle construction: cosA_eff/sinA_eff are
% the rotation angle's cosine/sine multiplied by an availability indicator,
% so they are identically zero wherever the concept does not apply (intraop
% single-contact microelectrodes, and postop ring contacts 1/8, which have no
% facing direction). Its formula is set explicitly rather than through
% definemdlfm, because cond* must NOT be applied to the angle terms -- they
% are already zero for every cond=0 row, so cond:cosA_eff would be collinear
% with the cosA_eff main effect.
%
% Invoke: matlab -batch "SHARD=4; run('scripts/ablation_capture_preds2.m')"

clearvars -except SHARD; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
if ~exist('SHARD','var'), SHARD = 4; end

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
REF_MA = 1.0; VTA_THRESH = 200; AMPS = 0.5:0.5:7;

base = struct();
base.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
base.pamdata.CC=4; base.pamdata.Diam_load=2:10; base.pamdata.Diam_run=2:10;
base.pamdata.interp='linear';
base.threshintp=true; base.threshcorrect=true; base.applypca=true; base.ncomp=4;
base.SEtype={"Kapsel","(Kapsel)"}; base.truncate=false; base.useemg=false;
base.randomEffects='cond|hemID'; base.train=2;
base.n.intra=5054; base.n.post=2576;
segPred = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d',i),1:10,'UniformOutput',false)];

P = struct();

%% ---------------- SHARD 4: angle rung + homogeneous PAM ----------------
if SHARD == 4
    % --- angle rung, from the masked-angle feature checkpoint ---
    Sa = load(fullfile(ckDir,'supp_combined_full_masked_features.mat'));
    dA = Sa.dataComb; oA = Sa.ovComb;
    fprintf('angle features: %d flat rows, %d trajectories, hasAngle on %d rows (%.1f%%)\n', ...
        height(dA), height(oA), sum(dA.hasAngle), 100*mean(dA.hasAngle));
    if ~ismember('intraopthresh', oA.Properties.VariableNames)
        oA.intraopthresh = oA.ClinAny;
    end
    for testCond = [0 1]
        label = "postop"; if testCond==1, label="intraop"; end
        sT = base; sT.test = testCond; sT.applypca = false;
        sT.mdl.predictor = {'Amplitude','cosA_eff','sinA_eff'};
        sT = definemdlfm(sT);
        % Override: no cond* on the angle terms (see header).
        sT.fm = 'ClinAny ~ cond*Amplitude + Amplitude*cosA_eff + Amplitude*sinA_eff + (cond|hemID)';
        try
            [dOut, ovOut] = run_looAnalysis(dA, oA, sT, table2array(dA(:, ...
                arrayfun(@(k) sprintf('dist_%d',k), 1:10, 'UniformOutput', false))));
            key = matlab.lang.makeValidName(sprintf('seg_angle_%s', label));
            P.(key).fm = sT.fm;
            P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), double(ovOut.cond), ...
                string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
            P.(key).flat = table(string(dOut.Code), string(dOut.hemID), double(dOut.cond), ...
                dOut.ClinAny, dOut.yhat, 'VariableNames', {'Code','hemID','cond','y','p'});
            fprintf('  captured %-26s nTraj=%d\n', key, height(P.(key).traj));
        catch ME
            fprintf('  FAILED angle %s: %s\n', label, ME.message);
        end
        save(fullfile(ckDir,'supp_ablation_preds_mre_shard4.mat'), 'P', '-v7.3');
    end

    % --- PAM on homogeneous tissue ---
    for testCond = [0 1]
        label = "postop"; if testCond==1, label="intraop"; end
        sL = base; sL.test = testCond;
        sL.pamdata.variant = '_GM_homogeneous_';   % intraop + postop both homogeneous
        sL.n.post = 2464;
        sL.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];
        sL = definemdlfm(sL);
        try
            [d, PAMload, ov] = loadpamdata(sL);
            [PAM, sL] = interpPAMdata(PAMload, sL);
            PAM = reshape(PAM, [], sL.pamdata.nrun)';
            wPAM = ApplyDiamWeightPAM(PAM, sL);
            sT = sL; sT.mdl.predictor = segPred; sT = definemdlfm(sT);
            [dOut, ovOut] = run_looAnalysis(d, ov, sT, wPAM);
            key = matlab.lang.makeValidName(sprintf('seg_PAMhomog_%s', label));
            P.(key).fm = sT.fm;
            P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), double(ovOut.cond), ...
                string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
            P.(key).flat = table(string(dOut.Code), string(dOut.hemID), double(dOut.cond), ...
                dOut.ClinAny, dOut.yhat, 'VariableNames', {'Code','hemID','cond','y','p'});
            fprintf('  captured %-26s nTraj=%d\n', key, height(P.(key).traj));
        catch ME
            fprintf('  FAILED PAMhomog %s: %s\n', label, ME.message);
        end
        save(fullfile(ckDir,'supp_ablation_preds_mre_shard4.mat'), 'P', '-v7.3');
    end
end

%% ---------------- SHARD 5: homogeneous field rungs ----------------
if SHARD == 5
    Sc = load(fullfile(ckDir,'supp_distance_tipcorrected_features.mat'));
    dataComb = Sc.dataComb; ovComb = Sc.ovComb;
    Si = load(fullfile(ckDir,'supp_vta_fibermax_homog_intraop.mat'));
    Sp = load(fullfile(ckDir,'supp_vta_fibermax_homog_postop.mat'));
    fm = cell(528,1); fm(1:352)=Si.fiberMaxAll(1:352); fm(353:528)=Sp.fiberMaxAll(353:528);
    fprintf('homogeneous fiber_max coverage: %d/528\n', sum(~cellfun(@isempty,fm)));

    vtaF=nan(height(dataComb),10); fldF=nan(height(dataComb),10); lfldF=nan(height(dataComb),10);
    for i = 1:528
        if isempty(fm{i}), continue; end
        v = fm{i}; rows = (i-1)*14 + (1:14);
        for a = 1:14
            sc = AMPS(a)/REF_MA; r = rows(a);
            vtaF(r,:)  = 100*mean(v*sc >= VTA_THRESH, 2)';
            fldF(r,:)  = mean(v*sc, 2)';
            lfldF(r,:) = mean(log1p(v*sc), 2)';
        end
    end
    specs = {'seg_vtahomog', vtaF; 'seg_fieldhomog', fldF; 'seg_logfieldhomog', lfldF};
    for s = 1:size(specs,1)
        for testCond = [0 1]
            label = "postop"; if testCond==1, label="intraop"; end
            dC = dataComb; oC = ovComb; oC.intraopthresh = oC.ClinAny;
            sT = base; sT.test = testCond; sT.applypca = true;
            sT.mdl.predictor = segPred; sT = definemdlfm(sT);
            try
                [dOut, ovOut] = run_looAnalysis(dC, oC, sT, specs{s,2});
                key = matlab.lang.makeValidName(sprintf('%s_%s', specs{s,1}, label));
                P.(key).fm = sT.fm;
                P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), double(ovOut.cond), ...
                    string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                    'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
                P.(key).flat = table(string(dOut.Code), string(dOut.hemID), double(dOut.cond), ...
                    dOut.ClinAny, dOut.yhat, 'VariableNames', {'Code','hemID','cond','y','p'});
                fprintf('  captured %-26s nTraj=%d\n', key, height(P.(key).traj));
            catch ME
                fprintf('  FAILED %s %s: %s\n', specs{s,1}, label, ME.message);
            end
            save(fullfile(ckDir,'supp_ablation_preds_mre_shard5.mat'), 'P', '-v7.3');
        end
    end
end
fprintf('\n==== capture2 complete (shard %d) ====\n', SHARD);
