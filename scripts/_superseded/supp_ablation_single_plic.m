% supp_ablation_single_plic.m
%
% The whole-PLIC (single-scalar) column of the 2x4 ablation grid:
% {distance, VTA, E-field, log E-field} reduced to ONE number per contact,
% so each pairs against its own ten-segment counterpart and the grid isolates
% the fine anatomical gradient rather than the choice of physics.
%
%   dist_single     Euclidean distance, active contact -> nearest PLIC fibre
%   vta_single      % of all 1000 PLIC fibres above 200 V/m
%   field_single    mean per-fibre peak field over all 1000 fibres
%   logfield_single mean of log1p(field) over all 1000 fibres
%
% Reducing per-segment values by their mean across the 10 segments is exactly
% a grand mean over all 1000 fibres, since every segment holds 100 fibres --
% so these are genuine whole-PLIC scalars, not segment averages of a gradient.
%
% SPM heterogeneous fields (the decided full model), train=2 pooled,
% (cond|hemID), evaluated on postop (test=0) and intraop (test=1). Same
% 528-row scaffold and row order as supp_efield_vcm_matrix.m, so every cell
% of the grid sits on an identical sample.
%
% PAM's single-scalar cell is already done -- see supp_ablation_m0_m5.m (M5,
% diameter-weighted total activation).

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
REF_MA     = 1.0;
VTA_THRESH = 200;        % V/m
AMPS       = 0.5:0.5:7;

Sc = load(fullfile(repoRoot, 'supp_distance_tipcorrected_features.mat'));
dataComb = Sc.dataComb; ovComb = Sc.ovComb;
Si = load(fullfile(repoRoot, 'supp_vta_fibermax_spm_intraop.mat'));
Sp = load(fullfile(repoRoot, 'supp_vta_fibermax_spm_postop_reextract.mat'));
fm = cell(528,1); fm(1:352) = Si.fiberMaxAll(1:352); fm(353:528) = Sp.fiberMaxAll(353:528);
fprintf('Scaffold %d rows / %d trajectories; fiber_max coverage %d/528\n', ...
    height(dataComb), height(ovComb), sum(~cellfun(@isempty, fm)));

% Build the three field-derived single scalars, per trajectory x amplitude.
vta1 = nan(528, numel(AMPS)); fld1 = nan(528, numel(AMPS)); lfld1 = nan(528, numel(AMPS));
for i = 1:528
    if isempty(fm{i}), continue; end
    v = fm{i};                                  % [10 x 100] V/m at REF_MA
    allf = v(:);                                % all 1000 fibres
    for a = 1:numel(AMPS)
        sc = AMPS(a) / REF_MA;
        vta1(i,a)  = 100 * mean(allf * sc >= VTA_THRESH);
        fld1(i,a)  = mean(allf) * sc;
        lfld1(i,a) = mean(log1p(allf * sc));
    end
end

settings = struct();
settings.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run = 2:10; settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true;
settings.applypca = false; settings.ncomp = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false; settings.useemg = false;
settings.randomEffects = 'cond|hemID';
settings.train = 2;
settings.n.intra = 5054; settings.n.post = 2576;

% 10-segment distance columns are passed as wPAMorig purely so
% run_looAnalysis's unconditional applypcaonpam call succeeds; the formula
% uses raw single-scalar columns only, so the PCA output is never referenced.
distSegCols = Sc.distSegCols;
wDummy = table2array(dataComb(:, distSegCols));

rungs = {'dist_single', 'distWhole', []; ...
         'vta_single',  'vta1',      vta1; ...
         'field_single','fld1',      fld1; ...
         'logfield_single','lfld1',  lfld1};

R = struct();
for r = 1:size(rungs,1)
    name = rungs{r,1}; col = rungs{r,2}; mat = rungs{r,3};
    fprintf('\n################ %s ################\n', name);
    dC = dataComb; oC = ovComb;
    if ~isempty(mat)
        flat = nan(height(dC), 1);
        for i = 1:528
            flat((i-1)*14 + (1:14)) = mat(i,:)';
        end
        dC.(col) = flat;
        oC.(col) = mat(:,1);
    end
    oC.intraopthresh = oC.ClinAny;

    for testCond = [0, 1]
        label = "postop"; if testCond == 1, label = "intraop"; end
        sT = settings;
        sT.mdl.predictor = {'Amplitude', col};
        sT.test = testCond;
        sT = definemdlfm(sT);
        [dOut, ovOut] = run_looAnalysis(dC, oC, sT, wDummy);
        [st, ~, ovOut] = mdl_stats(dOut, ovOut, sT);
        fprintf('  %-16s %-7s : AUC=%.3f  COD=%6.2f%%  MAE=%.3f  n=%d\n', ...
            name, label, st.AUC, st.R2*100, st.MAE, st.n);
        key = matlab.lang.makeValidName(sprintf('%s_%s', name, label));
        R.(key).stats = st;
        if testCond == 0
            try
                ovR = ovOut; ovR.Contact = categorical(ovR.Contact);
                rk = topBottomAccuracy_new(ovR, '1', 1);
                rr = rk(strcmp(rk.contactMode,'dir_level') & strcmp(rk.mode,'bottom'), :);
                fprintf('  %-16s ranking dir_level/bottom = %.1f%% (chance %.1f%%, p=%.3g)\n', ...
                    name, rr.acc_pct, rr.chance_pct, rr.pval);
                R.(key).ranking = rk;
            catch ME
                fprintf('  WARN ranking failed: %s\n', ME.message);
            end
        end
        save(fullfile(repoRoot, 'supp_ablation_single_plic_results.mat'), 'R');
    end
end
fprintf('\n==== whole-PLIC single-scalar rungs complete ====\n');
