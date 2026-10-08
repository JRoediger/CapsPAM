% probe_postop_distance_field_monotonicity.m
%
% Does the "point source => field is a monotonic function of distance"
% argument, established for intraop (Spearman rho -0.97..-0.998 on a single
% ring microelectrode), also hold POSTOP?
%
% The SenSight lead is 1-3-3-1: contacts 1 and 8 are full rings and in
% monopolar review behave like a point/ring source, while contacts 2-7 are
% individual 120-degree segments whose field is directional. If the argument
% is geometry-driven rather than cohort-driven, |rho| should be high for the
% ring contacts and markedly lower for the segmented ones.
%
% Per postop contact: sample every PLIC fibre point, compute (a) Euclidean
% distance to the contact centroid (reco.scrf.coords_mm, the same space the
% fields were solved in) and (b) field magnitude at that point, then take
% Spearman rho over all sampled points. Nearest-voxel sampling, matching
% efield_fiber_max_gmfixed.m -- adequate for a rank statistic.
%
% NOTE on scope: only the 8 physically simulated contacts exist in this
% dataset (verified: distinct Contact values are 1..8, 184 combos x 14
% amplitudes). Ring-mode stimulation of levels 2 and 3 -- all three segments
% at 33% current -- was never simulated, so it cannot be tested here.

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));

DATA_ROOT  = 'F:\IC-PAM\OGER_Analyse\Data';
lokas_root = fullfile(DATA_ROOT, 'Imaging', 'Lokas');
bids_root  = 'G:\ICPAMv3backup\derivatives\leaddbs';
plic_dir   = fullfile(DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
fdir       = fullfile(DATA_ROOT, 'Efields', 'EFields_SPM', 'postop_extracted');

Sref = load(fullfile(repoRoot, 'supp_wpa_vta_fibermax_spm_postop_full.mat'));
ov   = Sref.ov_post;
postIdx = find(double(ov.cond) == 1);

segCache = containers.Map(); recoCache = containers.Map();
rows = [];
for ii = 1:numel(postIdx)
    i = postIdx(ii);
    code = string(ov.Code(i)); side = string(ov.Side(i));
    contactnum = double(string(ov.Contact(i)));
    hemi = 'L'; if strcmpi(side,'right'), hemi = 'R'; end
    f = fullfile(fdir, sprintf('sub-%s_sim-4D_efield_model-ossdbs_hemi-%s_desc-C%d.nii', code, hemi, contactnum));
    if ~isfile(f), continue; end

    if ~isKey(recoCache, code)
        recoCache(code) = get_reco_with_scrf(char(code), lokas_root, bids_root);
    end
    reco = recoCache(code);
    sideidx = 1; if side == "left", sideidx = 2; end
    if isempty(reco) || ~isfield(reco,'scrf') || numel(reco.scrf.coords_mm) < sideidx ...
            || size(reco.scrf.coords_mm{sideidx},1) < 8, continue; end
    centroid = reco.scrf.coords_mm{sideidx}(contactnum, :);

    segkey = code + "_" + side;
    if ~isKey(segCache, segkey)
        segs = [];
        try
            segs = warp_all_plic_segments_to_native(char(fullfile(bids_root, "sub-"+code)), plic_dir, char(side));
        catch
            try, segs = warp_all_plic_segments_to_native_classic(char(fullfile(lokas_root, code)), plic_dir, char(side)); catch, end
        end
        segCache(segkey) = segs;
    end
    segs = segCache(segkey);
    if isempty(segs), continue; end

    info = niftiinfo(f); img = niftiread(info);
    aff = info.Transform.T'; invaff = inv(aff);
    slope = info.raw.scl_slope; if slope == 0, slope = 1; end
    mag = slope * sqrt(double(img(:,:,:,1)).^2 + double(img(:,:,:,2)).^2 + double(img(:,:,:,3)).^2);
    sz = size(mag);

    pts = vertcat(segs{:});                 % all PLIC fibre points, [N x 4]
    pts = pts(1:3:end, :);                  % subsample for speed
    vox = (invaff * [pts(:,1:3)'; ones(1,size(pts,1))])';
    vox = round(vox(:,1:3));
    inb = all(vox >= 0, 2) & vox(:,1) < sz(1) & vox(:,2) < sz(2) & vox(:,3) < sz(3);
    if sum(inb) < 50, continue; end
    lin = sub2ind(sz, vox(inb,1)+1, vox(inb,2)+1, vox(inb,3)+1);
    E = mag(lin);
    D = sqrt(sum((pts(inb,1:3) - centroid).^2, 2));
    keep = E > 0;                           % points inside the solved window
    if sum(keep) < 50, continue; end
    rho = corr(D(keep), E(keep), 'Type', 'Spearman');
    isRing = ismember(contactnum, [1 8]);
    rows = [rows; struct('code',code,'side',side,'contact',contactnum, ...
            'isRing',isRing,'rho',rho,'n',sum(keep))]; %#ok<AGROW>
end

T = struct2table(rows);
fprintf('\nSampled %d postop contacts (%d ring, %d segmented)\n', ...
    height(T), sum(T.isRing), sum(~T.isRing));
for grp = [true false]
    g = T(T.isRing == grp, :);
    nm = 'RING (1,8)    '; if ~grp, nm = 'SEGMENTED (2-7)'; end
    fprintf('%s n=%3d | rho: median=%7.4f  mean=%7.4f  IQR=[%7.4f %7.4f]  range=[%7.4f %7.4f]\n', ...
        nm, height(g), median(g.rho), mean(g.rho), prctile(g.rho,25), prctile(g.rho,75), min(g.rho), max(g.rho));
end
p = ranksum(T.rho(T.isRing), T.rho(~T.isRing));
fprintf('\nring vs segmented, Wilcoxon rank-sum on rho: p=%.4g\n', p);
fprintf('\nper-contact-number medians:\n');
for c = 1:8
    g = T(T.contact == c, :);
    if isempty(g), continue; end
    if ismember(c,[1 8]), lbl = 'ring'; else, lbl = 'seg'; end
    fprintf('  contact %d (%4s): median rho=%7.4f  (n=%d)\n', c, lbl, median(g.rho), height(g));
end
save(fullfile(repoRoot,'supp_postop_distance_field_monotonicity.mat'), 'T');
