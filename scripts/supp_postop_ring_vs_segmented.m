% supp_postop_ring_vs_segmented.m
%
% Postop-only models (train=0/test=0) fitted SEPARATELY on ring contacts
% (1, 8) and on segmented contacts (2-7), for four ten-segment feature
% families: distance, mean E-field, log-aggregated E-field, and PAM.
%
% WHY: the SenSight lead is 1-3-3-1, so contacts 1 and 8 are full rings and
% behave as point/ring sources in monopolar review, while 2-7 are directional
% 120-degree segments. If Euclidean distance is an adequate proxy only where
% the source is point-like, distance should hold up comparatively better on
% the ring subset and lose ground to the field/PAM models on the segmented
% subset. This replaces an earlier, poorly-targeted test that correlated
% distance against field magnitude per contact: that statistic is dominated
% by 1/r^2 radial falloff and is nearly insensitive to the angular asymmetry
% that actually distinguishes a segment from a ring.
%
% All four families are joined onto the SAME postop rows by
% (Code, Side, Contact, Amplitude) so the subsets are identical across models.
%
% Fixed effects throughout: with one condition, (cond|hemID) is not estimable,
% and the earlier postop-only run showed a bare (1|hemID) uniformly slightly
% worse without changing any ordering. The RE choice only needs to be constant
% across the cells being compared.
%
% Caveat carried into the output: the ring subset is 44 trajectories from 22
% leads / 11 patients, so its COD is noisy; read ring-vs-segmented as a
% direction, not a precise effect size.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
REF_MA     = 1.0;
AMPS       = 0.5:0.5:7;

%% 1. PAM path: the canonical postop table
base = struct();
base.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
base.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
base.pamdata.CC = 4; base.pamdata.Diam_load = 2:10;
base.pamdata.Diam_run = 2:10; base.pamdata.interp = 'linear';
base.threshintp = true; base.threshcorrect = true;
base.applypca = true; base.ncomp = 4;
base.SEtype = {"Kapsel", "(Kapsel)"};
base.truncate = false; base.useemg = false;
base.randomEffects = 'cond|hemID';   % primary model; definemdlfm degrades this to (1|hemID)
% on single-cohort runs, where cond has no within-cluster contrast.
base.train = 0; base.test = 0;
base.n.intra = 5054; base.n.post = 2576;
base.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];
sL = definemdlfm(base);
[d, PAMload, ov] = loadpamdata(sL);
[PAM, sL] = interpPAMdata(PAMload, sL);
PAM = reshape(PAM, [], sL.pamdata.nrun)';
wPAM = ApplyDiamWeightPAM(PAM, sL);
fprintf('loadpamdata: %d flat rows, %d trajectories (postop rows: %d)\n', ...
    height(d), height(ov), sum(ov.cond==1));

keyOf = @(T) lower(string(T.Code)) + "|" + lower(string(T.Side)) + "|" + ...
             string(double(string(T.Contact)));
kOv = keyOf(ov);
kD  = keyOf(d) + "|" + string(round(d.Amplitude,2));

%% 2. Distance features from the pooled scaffold
Sc = load(fullfile(repoRoot,'supp_distance_tipcorrected_features.mat'));
kScD = lower(string(Sc.dataComb.Code)) + "|" + lower(string(Sc.dataComb.Side)) + "|" + ...
       string(double(string(Sc.dataComb.Contact))) + "|" + string(round(Sc.dataComb.Amplitude,2));
distCols = Sc.distSegCols;
[tf, loc] = ismember(kD, kScD);
distFeat = nan(height(d), 10);
distFeat(tf,:) = table2array(Sc.dataComb(loc(tf), distCols));
fprintf('distance join: %d/%d flat rows matched\n', sum(tf), height(d));

%% 3. Field features from the SPM postop fiber_max
Si = load(fullfile(repoRoot,'supp_vta_fibermax_spm_postop_reextract.mat'));
fmAll = Si.fiberMaxAll; ovRef = Si.ov_post;
kRef = lower(string(ovRef.Code)) + "|" + lower(string(ovRef.Side)) + "|" + ...
       string(double(string(ovRef.Contact)));
fldFeat = nan(height(d), 10); lfldFeat = nan(height(d), 10);
for i = 1:height(ov)
    j = find(kRef == kOv(i), 1);
    if isempty(j) || isempty(fmAll{j}), continue; end
    v = fmAll{j};                                  % [10 x 100] V/m at REF_MA
    rows = find(kD == (kOv(i) + "|" + string(round(AMPS',2))'));   %#ok<FNDSB>
    for a = 1:numel(AMPS)
        r = find(kD == kOv(i) + "|" + string(round(AMPS(a),2)), 1);
        if isempty(r), continue; end
        sc = AMPS(a)/REF_MA;
        fldFeat(r,:)  = mean(v*sc, 2)';
        lfldFeat(r,:) = mean(log1p(v*sc), 2)';
    end
end
fprintf('field join: %d/%d flat rows populated\n', sum(~isnan(fldFeat(:,1))), height(d));

%% 4. Fit each family on each contact subset
families = {'distance', distFeat; 'field', fldFeat; 'logfield', lfldFeat; 'PAM', wPAM};
subsets  = {'ring', [1 8]; 'segmented', 2:7};
R = struct();
for s = 1:size(subsets,1)
    sname = subsets{s,1}; clist = subsets{s,2};
    cOv = double(string(ov.Contact));
    cD  = double(string(d.Contact));
    keepOv = ov.cond==1 & ismember(cOv, clist);
    keepD  = d.cond==1  & ismember(cD,  clist);
    fprintf('\n################ subset: %s (contacts %s) -- %d trajectories, %d flat rows\n', ...
        sname, mat2str(clist), sum(keepOv), sum(keepD));
    for f = 1:size(families,1)
        fname = families{f,1}; F = families{f,2};
        sT = sL;
        sT.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d',i),1:10,'UniformOutput',false)];
        sT.applypca = true;
        sT = definemdlfm(sT);
        dS = d(keepD,:); ovS = ov(keepOv,:); Fs = F(keepD,:);
        if all(isnan(Fs(:))), fprintf('  %-9s %-10s : no features\n', fname, sname); continue; end
        try
            [dOut, ovOut] = run_looAnalysis(dS, ovS, sT, Fs);
            % Core metrics computed directly rather than via mdl_stats: that
            % function's directional-accuracy block selects contacts 2-7 and
            % reshapes to 3xN, which is empty (and errors) on a ring-only
            % subset. Computing AUC/COD/MAE here keeps both subsets scored
            % identically by the same code path.
            st = struct();
            [~,~,~, st.AUC] = perfcurve(dOut.ClinAny, dOut.yhat, 1);
            st.R2  = getCoD(ovOut.yhat, ovOut.ClinAny);
            st.MAE = nanmean(abs(ovOut.yhat - ovOut.ClinAny));
            st.n   = sum(~isnan(ovOut.yhat) & ~isnan(ovOut.ClinAny));
            fprintf('  %-9s %-10s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  n=%d\n', ...
                fname, sname, st.AUC, st.R2*100, st.MAE, st.n);
            key = matlab.lang.makeValidName(sprintf('%s_%s', fname, sname));
            R.(key).stats = st;
            if strcmp(sname,'segmented')
                try
                    rk = topBottomAccuracy_new(ovOut, '1', 1);
                    rr = rk(strcmp(rk.contactMode,'dir_level') & strcmp(rk.mode,'bottom'), :);
                    if ~isempty(rr)
                        fprintf('  %-9s %-10s   ranking dir_level/bottom = %.1f%% (chance %.1f%%, p=%.3g)\n', ...
                            fname, sname, rr.acc_pct, rr.chance_pct, rr.pval);
                    end
                    R.(key).ranking = rk;
                catch ME
                    fprintf('  %-9s %-10s   (ranking n/a: %s)\n', fname, sname, ME.message);
                end
            end
        catch ME
            fprintf('  %-9s %-10s : FAILED %s\n', fname, sname, ME.message);
        end
        save(fullfile(repoRoot,'supp_postop_ring_vs_segmented_results.mat'), 'R');
    end
end
fprintf('\n==== ring vs segmented postop models complete ====\n');
