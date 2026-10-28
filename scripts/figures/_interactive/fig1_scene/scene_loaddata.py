import matlab.engine, time
eng = matlab.engine.connect_matlab('scene')
code = r"""
run('<CAPSPAM_ROOT>\setupPath.m');
DATA_ROOT = '<DATA_ROOT>';
settings = struct(); settings.pth_clindata = fullfile(DATA_ROOT,'Ephys','TMSi'); settings.pth_pamdata = fullfile(DATA_ROOT,'KB_processed','PAM');
settings.pamdata.CC = 4; settings.pamdata.Diam_load = 2:10; settings.pamdata.Diam_run = 2:10; settings.pamdata.interp = 'linear';
settings.threshintp = true; settings.threshcorrect = true; settings.applypca = true; settings.ncomp = 4;
settings.SEtype = {"Kapsel","(Kapsel)"}; settings.useemg = false; settings.train = 2; settings.n.intra = 5054; settings.n.post = 2576;
settings.mdl.predictor = [{'Amplitude'}, arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];
s = definemdlfm(setfield(settings,'test',0));
t0 = tic; [d, PAMload, ov] = loadpamdata(s); [PAM, s] = interpPAMdata(PAMload, s); PAM = reshape(PAM, [], s.pamdata.nrun)'; wPAM = ApplyDiamWeightPAM(PAM, s);
fprintf('data loaded in %.0f s: %d rows, PAM %dx%d, wPAM %dx%d\n', toc(t0), height(d), size(PAM), size(wPAM));
Code = '<SUBJECT>'; Side = 'left';
cs = unique(string(d.Contact(d.Code == categorical({Code}) & d.Side == categorical({Side}) & d.cond == 1)));
fprintf('postop contacts for %s %s: %s\n', Code, Side, strjoin(cellstr(cs), ' '));
fprintf('%-8s %-6s %-8s | activation %% at 3.0 mA, segments I..X (CSTd_10..CSTd_1)\n', 'contact', 'label', 'thr[mA]');
lab = {'0','1A','1B','1C','2A','2B','2C','3'};
for c = 1:numel(cs)
    R = extract_site_activation(d, PAM, wPAM, s, Code, Side, cs(c), 3.0);
    fprintf('%-8s %-6s %-8.2f | %s\n', cs(c), lab{min(c,8)}, R.meta.ClinDouble, sprintf('%5.1f ', R.actSeg));
end
"""
t=time.time(); eng.eval(code, nargout=0); print('took %.0fs' % (time.time()-t))
