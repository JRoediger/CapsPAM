% Is the amplitude-only model's "predicted threshold" a real per-contact
% prediction, or a single population crossing point? Decides whether COD /
% MAE / Pearson r / contact-ranking are defined quantities for M0 at all.
clearvars; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath')); rng(42,'twister');
DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';
s = struct();
s.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi');
s.pth_pamdata  = fullfile(DATA_ROOT,'KB_processed','PAM');
s.pamdata.CC=4; s.pamdata.Diam_load=2:10; s.pamdata.Diam_run=2:10; s.pamdata.interp='linear';
s.threshintp=true; s.threshcorrect=true; s.ncomp=4; s.applypca=true;
s.SEtype={"Kapsel","(Kapsel)"}; s.truncate=false; s.useemg=false;
s.randomEffects='cond|hemID'; s.train=2; s.test=0;
s.n.intra=5054; s.n.post=2576;
s.mdl.predictor=[{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d',i),1:10,'UniformOutput',false)];
sL=definemdlfm(s);
[d,PAMload,ov]=loadpamdata(sL);
[PAM,sL]=interpPAMdata(PAMload,sL); PAM=reshape(PAM,[],sL.pamdata.nrun)';
wPAM=ApplyDiamWeightPAM(PAM,sL);
d.CSTtotal=mean(wPAM,2); ov.CSTtotal=mean(reshape(mean(wPAM,2),14,[]))';

for rung = ["M0","M5"]
    sT=sL;
    if rung=="M0", sT.mdl.predictor={'Amplitude'}; else, sT.mdl.predictor={'Amplitude','CSTtotal'}; end
    sT.applypca=false; sT=definemdlfm(sT);
    [~,ovOut]=run_looAnalysis(d,ov,sT,wPAM);
    p = ovOut(ovOut.cond==1,:);
    yh = p.yhat; ok=~isnan(yh);
    codes = string(p.Code(ok)); hem = string(p.hemID(ok)); y=yh(ok);
    % within-lead spread = can it distinguish contacts on the SAME electrode?
    uh = unique(hem); wsd=nan(numel(uh),1);
    for i=1:numel(uh), wsd(i)=std(y(hem==uh(i))); end
    up = unique(codes); psd=nan(numel(up),1);
    for i=1:numel(up), psd(i)=std(y(codes==up(i))); end
    fprintf('\n=== %s (formula: %s)\n', rung, sT.fm);
    fprintf('  predicted threshold: n=%d  overall SD=%.4f mA  range=[%.3f %.3f]\n', ...
        sum(ok), std(y), min(y), max(y));
    fprintf('  WITHIN-lead SD (mean over %d leads) = %.6f mA   max = %.6f\n', numel(uh), mean(wsd), max(wsd));
    fprintf('  WITHIN-patient SD (mean over %d pts) = %.6f mA\n', numel(up), mean(psd));
    fprintf('  n distinct predicted values = %d (of %d contacts)\n', numel(unique(round(y,6))), sum(ok));
end
