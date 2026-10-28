function R = extract_site_activation(d, PAM, wPAM, s, Code, Side, Contact, Amp)
% extract_site_activation  Activation profile of one stimulation setting.
%
%   R = extract_site_activation(d, PAM, wPAM, s, Code, Side, Contact, Amp)
%
%   d, PAM, wPAM, s : outputs of the run_all / fig4_panels loading pipeline
%                     (loadpamdata -> interpPAMdata -> reshape(...,[],nrun)' ->
%                     ApplyDiamWeightPAM)
%   Code, Side      : patient code (char) and 'left' | 'right'
%   Contact         : contact label as stored in d.Contact ('1'..'8' postop)
%   Amp             : amplitude in mA (0.5 ... 7.0)
%
%   R.row        row index in d
%   R.act        1x10 diameter-weighted activation (%) in CSTd_1..CSTd_10 order
%                (CSTd_k = segment (11-k); CSTd_1 = segment X posterolateral)
%   R.actSeg     1x10 the same in manuscript order I..X
%   R.actDiam    9x10 activation (%) per simulated diameter (2:10 um) x CSTd_k
%   R.actDiamPLIC 1x9 activation per diameter averaged over all ten segments
%                (segments hold equal fibre counts, so this is the whole-PLIC value)
%   R.fibdist    1x9 Firmin weights used for the weighting (sum 1)

nrow = height(d); nseg = size(wPAM, 2); nd = size(PAM, 1);
assert(size(PAM, 2) == nrow * nseg, 'PAM must be nDiam x (rows*segments); apply reshape(PAM,[],nrun)'' first.');
m = d.Code == categorical({Code}) & d.Side == categorical({Side}) & string(d.Contact) == string(Contact) & abs(d.Amplitude - Amp) < 1e-6;
r = find(m);
assert(numel(r) == 1, 'expected exactly one row, found %d (Code=%s Side=%s Contact=%s Amp=%g)', numel(r), Code, Side, string(Contact), Amp);
R.row = r;
R.act = wPAM(r, :);
R.actSeg = fliplr(R.act);
R.actDiam = nan(nd, nseg);
for k = 1:nseg, R.actDiam(:, k) = PAM(:, (k - 1) * nrow + r); end
R.actDiamPLIC = mean(R.actDiam, 2)';
R.diam = s.pamdata.Diam_run;
[~, R.fibdist] = ApplyDiamWeightPAM(PAM(:, 1:nrow), setfield(s, 'npred', 2)); %#ok<SFLD>  % weights only
R.meta = d(r, intersect(d.Properties.VariableNames, {'Code','Side','Contact','cond','Amplitude','ClinAny','ClinDouble'}, 'stable'));
end
