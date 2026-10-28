% electrode_rotation.m
%
% WP-G (reviewer R2-5): electrode contact rotation analysis.
%
% For each directional postop contact (SenSight indices 2-7), computes the
% rotation angle between the contact's facing direction and MNI anterior
% ([0 1 0]), in the plane perpendicular to the lead axis. This is a purely
% geometric property of the electrode's rotation -- it is NOT relative to
% the PLIC or any anatomical target (see project memory
% "wp-g-electrode-orientation" for why this differs from the original WP
% description, and "project-native-mni-tilt" for why MNI space, not native,
% is used: native space is not reliably axis-aligned with true anatomy).
%
% Produces:
%   1. A polar plot of observed vs. predicted threshold against angle.
%   2. A within-level (dir_level) top/bottom ranking-accuracy test using
%      angle alone as the predictor, via a leave-one-patient-out circular
%      regression (ClinAny ~ cos(angle) + sin(angle)), for comparison
%      against the full model's headline 84% within-level accuracy.
%
% Reconstructions come from a Lead-DBS v3 BIDS layout (set bids_root below):
%     <bids_root>/sub-<id>/reconstruction/sub-<id>_desc-reconstruction.mat

clearvars; close all; clc;

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');

%% 1. Data paths  <- CONFIGURE FOR YOUR SYSTEM
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
bids_root = data_paths('bids_root');

settings.pth_clindata  = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata   = fullfile(DATA_ROOT, 'KB_processed', 'PAM');

settings.pamdata.CC        = 4;
settings.pamdata.Diam_load = 2:10;
settings.pamdata.Diam_run  = 2:10;
settings.pamdata.interp    = 'linear';
settings.threshintp    = true;
settings.threshcorrect = true;
settings.applypca = true;
settings.ncomp    = 4;
settings.SEtype = {"Kapsel", "(Kapsel)"};
settings.truncate = false;
settings.randomEffects = 'cond|hemID';   % primary model; definemdlfm degrades this to (1|hemID)
% on single-cohort runs, where cond has no within-cluster contrast.
settings.useemg = false;
settings.train  = 2;
settings.n.intra = 5054;
settings.n.post  = 2576;
settings.mdl.predictor = [{'Amplitude'}, ...
    arrayfun(@(i) sprintf('CSTd_%d', i), 1:10, 'UniformOutput', false)];

%% 2. Postop LOOCV run (mirrors run_all.m Run 1) to get per-contact yhat/ClinAny
fprintf('=== Postop LOOCV run (train=both, test=0) ===\n');
s_post = definemdlfm(setfield(settings, 'test', 0)); %#ok<SFLD>
[d_post, PAMload_post, ov_post] = loadpamdata(s_post);
[PAM_post,  s_post]  = interpPAMdata(PAMload_post, s_post);
PAM_post = reshape(PAM_post, [], s_post.pamdata.nrun)';
[wPAM_post] = ApplyDiamWeightPAM(PAM_post, s_post);
[d_post, ov_post, glme_post, pcainfo_post] = run_looAnalysis(d_post, ov_post, s_post, wPAM_post);
[stats_post, ~, ov_post] = mdl_stats(d_post, ov_post, s_post);

post = ov_post(ov_post.cond == 1, :);
fprintf('n postop contact rows: %d (%d patients)\n', height(post), numel(unique(post.Code)));

%% 3. Per-contact rotation angle, MNI space (Side: right=reco side 1, left=reco side 2)
directional_idx = 2:7;
post.angle_deg = nan(height(post), 1);

patients = unique(post.Code, 'stable');
for i = 1:numel(patients)
    p = patients(i);
    recof = fullfile(bids_root, "sub-"+string(p), "reconstruction", ...
                     "sub-"+string(p)+"_desc-reconstruction.mat");
    if ~isfile(recof)
        warning('supp_wpg_orientation: reconstruction missing for %s', p); continue
    end
    r = load(recof); reco = r.reco;
    facing = contact_facing_directions(reco.mni);

    rows_p = find(post.Code == p);
    for row = rows_p'
        switch string(post.Side(row))
            case "right", side = 1;
            case "left",  side = 2;
            otherwise,    continue
        end
        if isempty(reco.mni.coords_mm{side}) || size(reco.mni.coords_mm{side}, 1) < 8
            continue
        end
        contactnum = str2double(string(post.Contact(row)));
        if isnan(contactnum) || ~ismember(contactnum, directional_idx)
            continue   % ring contacts (1, 8): no facing direction
        end
        m        = reco.mni.markers(side);
        axis_vec = m.tail - m.head; axis_vec = axis_vec / norm(axis_vec);
        % mirrorLeft: pool left+right in a common anatomical convention --
        % see contact_rotation_angle.m header for why this is required.
        ang      = contact_rotation_angle(facing{side}, axis_vec, [], side == 2);
        post.angle_deg(row) = ang(contactnum);
    end
end
fprintf('n rows with valid angle: %d / %d\n', sum(~isnan(post.angle_deg)), height(post));

%% 4. Sanity check: contacts 2 and 5 should predominantly face anterior (~0 deg)
circmean = @(a) mod(rad2deg(atan2(mean(sin(deg2rad(a))), mean(cos(deg2rad(a))))), 360);
a2 = post.angle_deg(post.Contact == '2' & ~isnan(post.angle_deg));
a5 = post.angle_deg(post.Contact == '5' & ~isnan(post.angle_deg));
fprintf('Contact 2: circular mean = %.1f deg (n=%d)\n', circmean(a2), numel(a2));
fprintf('Contact 5: circular mean = %.1f deg (n=%d)\n', circmean(a5), numel(a5));

%% 5. Polar plot: observed / predicted threshold vs. angle
h = plot_orientation_polar(post);
exportgraphics(h.figure, fullfile(repoRoot, 'results', 'features', 'electrode_rotation_polar.pdf'), 'ContentType', 'vector');
fprintf('Saved supp_wpg_orientation_polar.pdf\n');

%% 5b. Polar histogram: electrode rotational orientation (one value per
% electrode, using contact 2 -- the device's anterior-designated "A" segment
% -- as the reference contact; already left-right mirrored above).
angle_per_electrode = post.angle_deg(post.Contact == '2');
hHist = plot_orientation_histogram(angle_per_electrode, 'BinWidth', 15);
exportgraphics(hHist.figure, fullfile(repoRoot, 'results', 'features', 'electrode_rotation_histogram.pdf'), 'ContentType', 'vector');
fprintf('Saved supp_wpg_orientation_histogram.pdf\n');

%% 6. Angle-only within-level ranking accuracy (LOOCV circular regression)
usable  = ~isnan(post.angle_deg) & ~isnan(post.ClinAny);
fit_tbl = post(usable, :);

theta  = deg2rad(fit_tbl.angle_deg);
X_full = [cos(theta), sin(theta), ones(height(fit_tbl), 1)];
y_full = fit_tbl.ClinAny;

pats       = unique(fit_tbl.Code, 'stable');
yhat_angle = nan(height(fit_tbl), 1);
for i = 1:numel(pats)
    testMask  = fit_tbl.Code == pats(i);
    trainMask = ~testMask;
    b = X_full(trainMask, :) \ y_full(trainMask);
    yhat_angle(testMask) = X_full(testMask, :) * b;
end
fit_tbl.yhat = yhat_angle;

b_full     = X_full \ y_full;
amp        = hypot(b_full(1), b_full(2));
prefer_deg = mod(rad2deg(atan2(b_full(2), b_full(1))), 360);
r2_full    = 1 - sum((y_full - X_full*b_full).^2) / sum((y_full - mean(y_full)).^2);
fprintf(['Full-sample circular fit: amplitude = %.3f mA, preferred angle ' ...
         '(highest predicted threshold) = %.1f deg, R2 = %.3f\n'], amp, prefer_deg, r2_full);

fprintf('\n=== Angle-only within-level ranking accuracy (vs. full-model 84%% headline) ===\n');
res_angle = topBottomAccuracy_new(fit_tbl, '1', 1);
disp(res_angle(strcmp(res_angle.contactMode, 'dir_level'), :));

save(fullfile(ckDir, 'supp_wpg_orientation_results.mat'), ...
    'post', 'res_angle', 'fit_tbl', 'b_full', 'stats_post');
fprintf('Saved supp_wpg_orientation_results.mat\n');
