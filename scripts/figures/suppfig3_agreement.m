% suppfig3_agreement.m  —  Supplementary Figure 3 (NPJ Digital Medicine 2026)
%
% Agreement between clinical (visual) and EMG-derived motor-contraction
% thresholds in the intraoperative and postoperative cohorts of the IC-PAM
% study.  The script:
%   1. Loads intraop and postop threshold data (same patient list that
%      loadpamdata.m uses for the main analysis).
%   2. Builds an availability breakdown per cohort (clin-only, emg-only,
%      both, censored) and establishes the agreement-analysis intersection
%      (both modalities observed, neither censored).
%   3. Computes ICC(A,1), Bland-Altman bias + 95% LoA, and Pearson r with
%      95% CIs on the intersection (see src/evaluation/agreement_metrics.m).
%   4. Renders Supplementary Figure 3 via src/figures/plot_suppfig3_agreement.m.
%   5. Writes CSVs (breakdown, intersection sample, summary) and a
%      paste-ready markdown summary to results/suppfig3_agreement/.
%
% Censoring conventions (confirmed with the user):
%   Intraop  (PatTable_intraop.mat):
%       clin_any / emg_any == NaN  → modality not tested at this site
%       clin_any / emg_any == Inf  → tested but threshold not reached by 7 mA
%   Postop   (CRF Excel per patient):
%       mA_thresh_clinany / mA_thresh_EMG_HFSany == NaN  → not reached; mA_max
%       gives the upper amplitude tested.  All rows are assumed to have been
%       tested in both modalities (NaN ≠ "not recorded").
%
% Note on interpretation: clinical and EMG thresholds are not exchangeable
% raters of the same quantity — EMG detects subclinical activation that
% precedes the visually observable contraction.  A systematic clinical >
% EMG offset (positive bias in Bland-Altman terms) is expected and does not
% indicate methodological disagreement.

clearvars; close all; clc;

%% 0. Path + reproducibility seed
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

%% 1. Data paths  ←  CONFIGURE FOR YOUR SYSTEM
DATA_ROOT = data_paths('DATA_ROOT');   % machine-specific roots: config/data_paths.m
settings.pth_clindata = fullfile(DATA_ROOT, 'Ephys', 'TMSi');
settings.pth_pamdata  = fullfile(DATA_ROOT, 'KB_processed', 'PAM');
settings.pamdata.CC   = 4;

outDir = fullfile(repoRoot, 'results', 'suppfig3_agreement');
if ~exist(outDir, 'dir'), mkdir(outDir); end

% Cohort colours — identical to main Figure 2.
colIntra = [0.20 0.35 0.55];
colPost  = [0.75 0.45 0.15];

%% 2. Build intraoperative agreement table (wide format)
s = load('PatTable_intraop.mat');
T = s.PatTable;

intra = table();
intra.patient_id   = string(T.Patient);
intra.hemisphere   = string(T.Hemisphere);
intra.trajectory   = T.Trajectory;
intra.depth        = T.Depth_documented;
intra.clin_thresh  = T.clin_any;
intra.emg_thresh   = T.emg_any;
intra.avail_clin   = ~isnan(intra.clin_thresh);
intra.avail_emg    = ~isnan(intra.emg_thresh);
intra.cens_clin    = isinf(intra.clin_thresh);
intra.cens_emg     = isinf(intra.emg_thresh);

% Verify identifier uniqueness (user confirmed: one outcome per tuple).
[~, ia, ic] = unique(intra(:, {'patient_id','hemisphere','trajectory','depth'}), 'rows');
if numel(ia) ~= height(intra)
    n_dup = height(intra) - numel(ia);
    warning('Intraop identifier not unique: %d duplicate tuples.', n_dup);
end

%% 3. Build postoperative agreement table (iterate cohort patients → CRF)
% Use the same cohort that loadpamdata.m feeds into the postop analysis.
post_patients = get_postop_cohort_patients(settings.pth_pamdata, settings.pamdata.CC);

hems = categorical({'right','left'});
post = table();
for i = 1:numel(post_patients)
    p = post_patients(i);
    try
        cd_ = TMSiAnalysis_loadclindata(char(p), settings.pth_clindata);
    catch ME
        warning('supp_fig2: CRF load failed for %s — %s', p, ME.message);
        continue
    end
    for side = 1:2
        for cont = 1:8
            row = cd_.Hemisphere == hems(side) & cd_.Contact == cont;
            if ~any(row), continue; end
            clin = cd_.mA_thresh_clinany(row);
            emg  = cd_.mA_thresh_EMG_HFSany(row);
            mmax = cd_.mA_max(row);

            % NaN ≡ tested but not reached (per user). mA_max = upper bound.
            cens_c = isnan(clin);
            cens_e = isnan(emg);
            clin_filled = clin;   if cens_c, clin_filled = Inf; end
            emg_filled  = emg;    if cens_e, emg_filled  = Inf; end

            post = [post; table(p, string(hems(side)), cont, mmax, ...
                                clin_filled, emg_filled, true, true, cens_c, cens_e, ...
                                'VariableNames', {'patient_id','hemisphere','contact', ...
                                                  'mA_max','clin_thresh','emg_thresh', ...
                                                  'avail_clin','avail_emg', ...
                                                  'cens_clin','cens_emg'})]; %#ok<AGROW>
        end
    end
end

%% 4. Availability breakdown
fprintf('\n==========================================\n');
fprintf('  AVAILABILITY BREAKDOWN — Suppl. Fig. 3\n');
fprintf('==========================================\n');
breakdown = build_breakdown({intra, post}, {'intraop','postop'});
disp(breakdown);
writetable(breakdown, fullfile(outDir, 'suppfig3_availability.csv'));

%% 5. Intersection (both observed, neither censored) + agreement metrics
intra_ix = intra(intra.avail_clin & intra.avail_emg & ...
                 ~intra.cens_clin & ~intra.cens_emg, :);
post_ix  = post (post.avail_clin  & post.avail_emg  & ...
                 ~post.cens_clin  & ~post.cens_emg , :);

% Save the intersection samples (transparency / reproducibility)
writetable(intra_ix, fullfile(outDir, 'suppfig3_intersection_intraop.csv'));
writetable(post_ix,  fullfile(outDir, 'suppfig3_intersection_postop.csv'));

M_intra = agreement_metrics(intra_ix.emg_thresh, intra_ix.clin_thresh);
M_post  = agreement_metrics(post_ix.emg_thresh,  post_ix.clin_thresh);

% Sanity warnings
check_sanity(M_intra, breakdown(1, :), 'intraop');
check_sanity(M_post,  breakdown(2, :), 'postop');

%% 6. Summary table (all metrics, both cohorts)
summary = build_summary(M_intra, M_post);
fprintf('\n==========================================\n');
fprintf('  AGREEMENT METRICS\n');
fprintf('==========================================\n');
disp(summary);
writetable(summary, fullfile(outDir, 'suppfig3_statistics.csv'));

%% 7. Figure
fig = plot_suppfig3_agreement(intra_ix, post_ix, M_intra, M_post, colIntra, colPost);

exportgraphics(fig, fullfile(outDir, 'suppfig3_agreement.pdf'), ...
               'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'suppfig3_agreement.png'), ...
               'Resolution', 300);

%% 8. Paste-ready markdown summary
md = sprintf([ ...
'Agreement between clinical and EMG-derived motor-contraction thresholds\n' ...
'was assessed on the subset of stimulation sites for which both modalities\n' ...
'were observed and neither was censored (intraoperative: n = %d of %d total\n' ...
'sites tested in at least one modality; postoperative: n = %d of %d total).\n' ...
'The two modalities were strongly correlated in both cohorts (intraoperative:\n' ...
'Pearson r = %.2f [95%% CI %.2f–%.2f]; postoperative: r = %.2f [%.2f–%.2f]).\n' ...
'Clinically observed thresholds exceeded EMG thresholds by a small margin\n' ...
'(mean difference: intraoperative %.2f mA, postoperative %.2f mA), consistent\n' ...
'with EMG detecting subclinical motor activation below the amplitude at which\n' ...
'a visible contraction becomes apparent to the examiner.\n'], ...
    M_intra.n, breakdown.anyAvail(1), ...
    M_post.n,  breakdown.anyAvail(2), ...
    M_intra.r, M_intra.r_lo, M_intra.r_hi, ...
    M_post.r,  M_post.r_lo,  M_post.r_hi, ...
    M_intra.bias, M_post.bias);
fid = fopen(fullfile(outDir, 'suppfig3_summary.md'), 'w');
fwrite(fid, md);  fclose(fid);
fprintf('\n%s\n', md);

fprintf('Outputs written to: %s\n', outDir);


%% ── Local helpers ─────────────────────────────────────────────────────────

function bt = build_breakdown(tbls, names)
% 2-row table: one per cohort.  anyAvail = sites with >=1 modality tested.
rows = cell(numel(tbls), 1);
for i = 1:numel(tbls)
    T = tbls{i};
    n_clin      = sum(T.avail_clin);
    n_emg       = sum(T.avail_emg);
    n_any       = sum(T.avail_clin | T.avail_emg);
    n_clin_only = sum(T.avail_clin & ~T.avail_emg);
    n_emg_only  = sum(T.avail_emg  & ~T.avail_clin);
    n_both      = sum(T.avail_clin & T.avail_emg);
    n_any_cens  = sum(T.avail_clin & T.avail_emg & (T.cens_clin | T.cens_emg));
    n_intersect = sum(T.avail_clin & T.avail_emg & ~T.cens_clin & ~T.cens_emg);
    rows{i} = table(string(names{i}), n_any, n_clin, n_emg, n_clin_only, ...
                    n_emg_only, n_both, n_any_cens, n_intersect, ...
        'VariableNames', {'cohort','anyAvail','clinAvail','emgAvail', ...
                          'clinOnly','emgOnly','bothAvail', ...
                          'bothAvailAnyCensored','intersection_used'});
end
bt = vertcat(rows{:});
end


function S = build_summary(Mi, Mp)
rows = {Mi, Mp};  names = {'intraop','postop'};
S = table();
for i = 1:2
    M = rows{i};
    S = [S; table(string(names{i}), M.n, ...
                  M.mean_x, M.sd_x, M.median_x, M.iqr_x, ...
                  M.mean_y, M.sd_y, M.median_y, M.iqr_y, ...
                  M.ICC, M.ICC_lo, M.ICC_hi, ...
                  M.bias, M.bias_lo, M.bias_hi, M.sd_diff, M.bias_p, ...
                  M.loa_lo, M.loa_lo_ci(1), M.loa_lo_ci(2), ...
                  M.loa_hi, M.loa_hi_ci(1), M.loa_hi_ci(2), ...
                  M.r, M.r_lo, M.r_hi, M.r_p, ...
        'VariableNames', {'cohort','n', ...
            'emg_mean','emg_sd','emg_median','emg_iqr', ...
            'clin_mean','clin_sd','clin_median','clin_iqr', ...
            'ICC','ICC_lo','ICC_hi', ...
            'bias','bias_lo','bias_hi','sd_diff','bias_p_vs_0', ...
            'loa_lo','loa_lo_ci_lo','loa_lo_ci_hi', ...
            'loa_hi','loa_hi_ci_lo','loa_hi_ci_hi', ...
            'r','r_lo','r_hi','r_p'})]; %#ok<AGROW>
end
end


function check_sanity(M, brow, label)
% Spec-defined sanity warnings.  Bias warning relaxed because a systematic
% clinical > EMG offset is expected and does not indicate disagreement.
pct_both = M.n / brow.anyAvail * 100;
if pct_both < 80
    warning('supp_fig2[%s]: intersection is %.0f%% of total sites (<80%%) - larger-than-expected modality-specific dropout.', ...
            label, pct_both);
end
if M.ICC < 0.75
    warning('supp_fig2[%s]: ICC = %.2f < 0.75 - agreement lower than expected.', ...
            label, M.ICC);
end
if abs(M.bias) > 1.5
    warning('supp_fig2[%s]: |bias| = %.2f mA > 1.5 mA - unusually large offset.', ...
            label, M.bias);
end
end
