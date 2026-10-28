import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
addpath('<OUT_DIR>');
out = '<OUT_DIR>\panels\';
Code = '<SUBJECT>'; amp = 3;
close(findobj(0,'Type','figure','-regexp','Name','^Fig1 micro pam_(plic|seg)_fav_1A'));
%% Firmin sample (as archived driver: nsample 4000, packing seed 2)
SF = load('<CAPSPAM_ROOT>\reference_data\FirminLilacHistogram.mat');
nsample = 4000; bins = 0.1:0.1:15; fibdist_abs = nan(length(bins),1);
for ci = 1:length(bins), fibdist_abs(ci) = sum(SF.Firminlilachistogram1(SF.Firminlilachistogram1(:,1) < bins(ci), 2)); end
fibdist_abs = fibdist_abs / fibdist_abs(end); [fibdist_abs, uIdx] = unique(fibdist_abs, 'last'); bins = bins(uIdx);
rng(1); fibsample = interp1(fibdist_abs, bins, rand(nsample*100,1), 'linear', 'extrap'); fibsample(fibsample < 0.1 | fibsample > 15) = [];
segColor = [0.25 0.45 0.50]; actCol = [156 83 53]/255; lineCol = [0.44 0.18 0.13];
%% VTA per segment
Sv = load('<CAPSPAM_ROOT>\results\checkpoints\supp_vta_fibermax_spm_postop_reextract.mat'); ov = Sv.ov_post;
getvta = @(c) vta_segment_pct(Sv.fiberMaxAll{find(string(ov.Code)==Code & string(ov.Side)=="left" & string(ov.Contact)==string(c),1)}, amp, 1, 200)';
SET = {'bad_1B','3'};
microPos = [1 49 2752 1029]; insetPos = [773 299 441 280];
for si = 1:size(SET,1)
    tag = SET{si,1}; cnum = SET{si,2};
    R = extract_site_activation(d, PAM, wPAM, s, Code, 'left', cnum, amp); [~, kmax] = max(R.act);
    vta = getvta(cnum); [~, kv] = max(vta);
    pamPLIC = R.actDiamPLIC; pamSeg = R.actDiam(:, kmax)';
    vtaPLIC = mean(vta) * ones(1,9); vtaSeg = vta(kv) * ones(1,9);
    fprintf('\n%s (contact %s): most activated segment CSTd_%d (PAM %.1f%%), max-VTA segment CSTd_%d (%.0f%%), mean VTA %.1f%%\n', tag, cnum, kmax, R.act(kmax), kv, vta(kv), mean(vta));
    fprintf('  PAM per diameter 2..10 um, whole PLIC: %s\n  PAM per diameter, segment CSTd_%d  : %s\n', sprintf('%5.1f ', pamPLIC), kmax, sprintf('%5.1f ', pamSeg));
    t0 = tic;
    fig1_micro_panel(fibsample, nsample, segColor, pamPLIC, actCol, ['pam_plic_' tag], microPos, out);
    fig1_micro_panel(fibsample, nsample, segColor, pamSeg,  actCol, ['pam_seg_' tag],  microPos, out);
    fprintf('  4 micro panels in %.0f s\n', toc(t0));
    save([out 'micro_vectors_' tag '.mat'], 'pamPLIC', 'pamSeg', 'vtaPLIC', 'vtaSeg', 'vta', 'kmax', 'kv');
end
fprintf('all done\n');
"""
t=time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
