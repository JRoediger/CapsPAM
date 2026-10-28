import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
out = '<OUT_DIR>\panels\';
repoRoot = '<CAPSPAM_ROOT>'; rng(42, 'twister');
Code = '<SUBJECT>';
%% settings exactly as run_all.m (postop run: test = 0, train = both, (cond|hemID), marginalised RE)
st = struct(); st.pth_clindata = fullfile('<DATA_ROOT>','Ephys','TMSi'); st.pth_pamdata = fullfile('<DATA_ROOT>','KB_processed','PAM');
st.pamdata.CC = 4; st.pamdata.Diam_load = 2:10; st.pamdata.Diam_run = 2:10; st.pamdata.interp = 'linear';
st.threshintp = true; st.threshcorrect = true; st.applypca = true; st.ncomp = 4; st.SEtype = {"Kapsel","(Kapsel)"};
st.truncate = false; st.randomEffects = 'cond|hemID'; st.marginalizeRE = true; st.useemg = false; st.train = 2; st.n.intra = 5054; st.n.post = 2576;
st.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
sP = definemdlfm(setfield(st, 'test', 0));
[dP, PAMloadP, ovP] = loadpamdata(sP); [PAMP, sP] = interpPAMdata(PAMloadP, sP); PAMP = reshape(PAMP, [], sP.pamdata.nrun)'; wPAMP = ApplyDiamWeightPAM(PAMP, sP);
%% ten-segment VTA features (as supp_ablation_capture_preds.m)
Sc = load(fullfile(repoRoot,'supp_distance_tipcorrected_features.mat'));
kA = lower(string(ovP.Code))+"|"+lower(string(ovP.Side))+"|"+lower(string(ovP.Contact));
kB = lower(string(Sc.ovComb.Code))+"|"+lower(string(Sc.ovComb.Side))+"|"+lower(string(Sc.ovComb.Contact));
assert(all(kA == kB), 'row order differs from scaffold');
Si = load(fullfile(repoRoot,'supp_vta_fibermax_spm_intraop.mat')); Sp = load(fullfile(repoRoot,'supp_vta_fibermax_spm_postop_reextract.mat'));
fmc = cell(528,1); fmc(1:352) = Si.fiberMaxAll(1:352); fmc(353:528) = Sp.fiberMaxAll(353:528);
AMPS = 0.5:0.5:7; vtaF = nan(height(dP),10);
for i = 1:height(ovP)
    if isempty(fmc{i}), continue; end
    for a = 1:14, vtaF((i-1)*14+a,:) = 100*mean(fmc{i}*AMPS(a) >= 200, 2)'; end
end
%% LOO runs (identical to the ablation / Fig. 3a pipeline)
t0 = tic; [dPAM, ovPAM] = run_looAnalysis(dP, ovP, sP, wPAMP); fprintf('PAM LOO done in %.0f s\n', toc(t0));
sV = sP; sV.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('f_%d',i),1:10,'UniformOutput',false)]; sV = definemdlfm(sV);
t0 = tic; [dVTA, ovVTA] = run_looAnalysis(dP, ovP, sV, vtaF); fprintf('VTA LOO done in %.0f s\n', toc(t0));
%% extract the example lead
pick = @(T, c, amp) T(T.Code == categorical({Code}) & T.Side == categorical({'left'}) & string(T.Contact) == string(c) & abs(T.Amplitude - amp) < 1e-6, :);
pickov = @(T, c) T(T.Code == categorical({Code}) & T.Side == categorical({'left'}) & string(T.Contact) == string(c), :);
PRED = struct();
for cc = {'6','2'}
    for mdl = {'PAM','VTA'}
        if mdl{1} == "PAM", D = dPAM; O = ovPAM; else, D = dVTA; O = ovVTA; end
        r = pick(D, cc{1}, 3); o = pickov(O, cc{1});
        key = sprintf('%s_c%s', mdl{1}, cc{1});
        PRED.(key) = struct('p', r.yhat, 'lo', r.yhatlCI, 'hi', r.yhatuCI, 'obs', r.ClinAny, 'thr_pred', o.yhat, 'thr_lo', o.yhatlCI, 'thr_hi', o.yhatuCI, 'thr_obs', o.ClinAny);
        fprintf('%-4s contact %s @3 mA: p = %.2f (95%% CI %.2f-%.2f), observed %d | predicted threshold %.2f mA (%.2f-%.2f), observed %.2f\n', mdl{1}, cc{1}, r.yhat, r.yhatlCI, r.yhatuCI, r.ClinAny, o.yhat, o.yhatlCI, o.yhatuCI, o.ClinAny);
    end
end
% full curves for reference (0.5..7 mA) for both models / contacts
for cc = {'6','2'}
    for mdl = {'PAM','VTA'}
        if mdl{1} == "PAM", D = dPAM; else, D = dVTA; end
        r = D(D.Code == categorical({Code}) & D.Side == categorical({'left'}) & string(D.Contact) == string(cc{1}), :); [~, o] = sort(r.Amplitude);
        PRED.(sprintf('%s_c%s', mdl{1}, cc{1})).curve = [r.Amplitude(o) r.yhat(o) r.yhatlCI(o) r.yhatuCI(o)];
    end
end
save([out 'predictions_example_lead.mat'], 'PRED');
fprintf('saved\n');
"""
t=time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
