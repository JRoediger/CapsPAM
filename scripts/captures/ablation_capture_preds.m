% ablation_capture_preds.m
%
% Re-fits every cell of the variant-B ablation once and SAVES the per-row
% out-of-fold predictions, which none of the earlier scripts did (they stored
% summary stats only). Those predictions are what the cluster bootstrap
% resamples; without them no interval can be computed.
%
% Cells: {distance, VTA@200, mean field, log field, PAM} x {ten-segment,
% whole-PLIC scalar} x {postop, intraop}, plus M0 (amplitude only).
% SPM heterogeneous fields, train=2 pooled, (cond|hemID).
%
% Shard with: matlab -batch "SHARD=k; run('scripts/ablation_capture_preds.m')"
% k = 1..3 splits the model specs so three processes can run in parallel.
%
% Saves per cell: trajectory-level (hemID, Code, cond, Contact, ClinAny=observed
% threshold, yhat=predicted threshold) for COD/MAE, and flat-level
% (hemID, ClinAny binary, yhat probability) for AUC.
% Ranking CIs are NOT needed here -- topBottomAccuracy_new already bootstraps
% 5000 times resampling hemID groups, i.e. hemisphere-level clustering.
%
% NOTE (8 Oct 2026): the shipped .mat from this script was produced BEFORE
% settings.marginalizeRE was added, i.e. with held-out predictions evaluated at
% a random-effects vector of zero. That setting now defaults to TRUE, so a fresh
% run of this script produces population-average probabilities instead. The
% trajectory-level outputs (thresholds, and so COD, MAE and ranking) are
% bit-identical either way; the row-level .flat probabilities are not, so Brier
% and calibration computed from a fresh run will differ from the shipped file.
% Set marginalizeRE = false explicitly to reproduce the shipped .mat exactly.

clearvars -except SHARD; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
if ~exist('SHARD','var'), SHARD = 0; end

DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
REF_MA = 1.0; VTA_THRESH = 200; AMPS = 0.5:0.5:7;

%% PAM path (canonical table)
base = struct();
base.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
base.pamdata.CC=4; base.pamdata.Diam_load=2:10; base.pamdata.Diam_run=2:10;
base.pamdata.interp='linear';
base.threshintp=true; base.threshcorrect=true; base.applypca=true; base.ncomp=4;
base.SEtype={"Kapsel","(Kapsel)"}; base.truncate=false; base.useemg=false;
base.randomEffects='cond|hemID'; base.train=2;
base.n.intra=5054; base.n.post=2576;
base.mdl.predictor=[{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];
sL = definemdlfm(setfield(base,'test',0)); %#ok<SFLD>
[d, PAMload, ov] = loadpamdata(sL);
[PAM, sL] = interpPAMdata(PAMload, sL);
PAM = reshape(PAM, [], sL.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, sL);

%% Scaffold (distance) + alignment check
Sc = load(fullfile(ckDir,'supp_distance_tipcorrected_features.mat'));
assert(height(Sc.ovComb)==height(ov) && height(Sc.dataComb)==height(d), ...
    'table sizes differ: scaffold %d/%d vs loadpamdata %d/%d', ...
    height(Sc.dataComb), height(Sc.ovComb), height(d), height(ov));
kA = lower(string(ov.Code))+"|"+lower(string(ov.Side))+"|"+lower(string(ov.Contact));
kB = lower(string(Sc.ovComb.Code))+"|"+lower(string(Sc.ovComb.Side))+"|"+lower(string(Sc.ovComb.Contact));
nMis = sum(kA ~= kB);
fprintf('positional alignment loadpamdata vs scaffold: %d/%d mismatches\n', nMis, numel(kA));
assert(nMis==0, 'row order differs -- cannot splice features positionally');
distFeat = table2array(Sc.dataComb(:, Sc.distSegCols));
distWhole = Sc.dataComb.distWhole;

%% Field features (SPM), ten-segment and whole-PLIC
Si = load(fullfile(ckDir,'supp_vta_fibermax_spm_intraop.mat'));
Sp = load(fullfile(ckDir,'supp_vta_fibermax_spm_postop_reextract.mat'));
fm = cell(528,1); fm(1:352)=Si.fiberMaxAll(1:352); fm(353:528)=Sp.fiberMaxAll(353:528);
nT = height(ov);
vtaF=nan(height(d),10); fldF=nan(height(d),10); lfldF=nan(height(d),10);
vta1=nan(height(d),1);  fld1=nan(height(d),1);  lfld1=nan(height(d),1);
for i = 1:nT
    if isempty(fm{i}), continue; end
    v = fm{i}; allf = v(:);
    rows = (i-1)*14 + (1:14);
    for a = 1:14
        sc = AMPS(a)/REF_MA; r = rows(a);
        vtaF(r,:)  = 100*mean(v*sc >= VTA_THRESH, 2)';
        fldF(r,:)  = mean(v*sc, 2)';
        lfldF(r,:) = mean(log1p(v*sc), 2)';
        vta1(r)  = 100*mean(allf*sc >= VTA_THRESH);
        fld1(r)  = mean(allf)*sc;
        lfld1(r) = mean(log1p(allf*sc));
    end
end
CSTtotal = mean(wPAM, 2);

%% Model specs
specs = { ...
 'seg_distance',  distFeat,  true,  {}; ...
 'seg_vta',       vtaF,      true,  {}; ...
 'seg_field',     fldF,      true,  {}; ...
 'seg_logfield',  lfldF,     true,  {}; ...
 'seg_PAM',       wPAM,      true,  {}; ...
 'one_distance',  [],        false, {'distWhole', distWhole}; ...
 'one_vta',       [],        false, {'vta1', vta1}; ...
 'one_field',     [],        false, {'fld1', fld1}; ...
 'one_logfield',  [],        false, {'lfld1', lfld1}; ...
 'one_PAM',       [],        false, {'CSTtotal', CSTtotal}; ...
 'M0_amplitude',  [],        false, {}};
if SHARD > 0
    % Shards 4 and 5 live in ablation_capture_preds2.m, not here, so
    % those slots are empty. Shard 6 re-runs spec 4 (log field) only: on
    % 8 Oct 2026 two shard-1 processes ran concurrently and the slower one
    % overwrote the complete 8-cell file with its own 7-cell state, losing
    % seg_logfield_intraop. Writing it under its own SHARD number means no
    % process can clobber another's output. Re-running postop too is
    % deliberate: it is deterministic under rng(42) and reproduces the
    % surviving shard-1 cell exactly, which is a free consistency check.
    edges = {1:4, 5:8, 9:11, [], [], 4};
    specs = specs(edges{SHARD}, :);
    fprintf('SHARD %d -> %d specs\n', SHARD, size(specs,1));
end

P = struct();
for s = 1:size(specs,1)
    nm = specs{s,1}; F = specs{s,2}; usePca = specs{s,3}; extra = specs{s,4};
    for testCond = [0 1]
        label = "postop"; if testCond==1, label="intraop"; end
        dS = d; ovS = ov;
        sT = base; sT.test = testCond; sT.applypca = usePca;
        if usePca
            sT.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d',i),1:10,'UniformOutput',false)];
            Fs = F;
        elseif isempty(extra)
            sT.mdl.predictor = {'Amplitude'};
            Fs = wPAM;                      % unused; keeps applypcaonpam valid
        else
            dS.(extra{1}) = extra{2};
            ovS.(extra{1}) = mean(reshape(extra{2},14,[]))';
            sT.mdl.predictor = {'Amplitude', extra{1}};
            Fs = wPAM;                      % unused
        end
        sT = definemdlfm(sT);
        try
            [dOut, ovOut] = run_looAnalysis(dS, ovS, sT, Fs);
            key = matlab.lang.makeValidName(sprintf('%s_%s', nm, label));
            P.(key).fm   = sT.fm;
            P.(key).traj = table(string(ovOut.Code), string(ovOut.hemID), double(ovOut.cond), ...
                string(ovOut.Contact), ovOut.ClinAny, ovOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','Contact','obs','pred'});
            P.(key).flat = table(string(dOut.Code), string(dOut.hemID), double(dOut.cond), ...
                dOut.ClinAny, dOut.yhat, ...
                'VariableNames', {'Code','hemID','cond','y','p'});
            fprintf('  captured %-26s (%s)  n_traj=%d  n_flat=%d\n', key, label, ...
                height(P.(key).traj), height(P.(key).flat));
        catch ME
            fprintf('  FAILED %s %s: %s\n', nm, label, ME.message);
        end
        save(fullfile(ckDir, sprintf('supp_ablation_preds_mre_shard%d.mat', SHARD)), 'P', '-v7.3');
    end
end
fprintf('\n==== capture complete (shard %d) ====\n', SHARD);
