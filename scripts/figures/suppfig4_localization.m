% suppfig4_localization.m  —  Supplementary Figure 4 (NPJ Digital Medicine 2026)
%
% Electrode localization agreement between intraoperative and postoperative
% reconstructions.  The reference point is the centre of contact 0 (the most
% ventral contact): its intraoperatively planned position (from stereotactic
% frame coordinates) is compared to its postoperatively reconstructed position
% (from CT via the Lead-DBS default pipeline).  DiffscrfNorm in the input file
% is the Euclidean norm of this planned-vs-reconstructed displacement per
% hemisphere, computed in patient native space.
%
% The figure shows:
%   - the distribution of contact-0 displacements across all hemispheres of
%     the intraoperative cohort, and
%   - highlights the subset of hemispheres belonging to the 11-patient postop
%     sub-cohort used for the main contact-level analysis, to demonstrate
%     that this subset is representative of the full cohort.
%
% Inputs:
%   reference_data/IntravsPostLokas_all.mat
%     table IntravsPostLokasall with (among others):
%       Code          patient hashed ID
%       Side          "left" / "right"
%       DiffscrfNorm  Euclidean distance planned vs. reconstructed C0 [mm]
%       SelectedPost  1 if hemisphere belongs to the postop sub-cohort

clearvars; close all; clc;

%% 0. Paths
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));

outDir = fullfile(repoRoot, 'results', 'suppfig4_localization');
if ~exist(outDir, 'dir'), mkdir(outDir); end

% Colours — identical palette to Supp Fig 2 / main Fig 2 (postop = orange).
colPost  = [0.75 0.45 0.15];
colOther = [0.60 0.60 0.60];

%% 1. Load and clean
s = load('IntravsPostLokas_all.mat');
T = s.IntravsPostLokasall;

keep = ~isnan(T.DiffscrfNorm) & ~isnan(T.SelectedPost);
n_dropped = sum(~keep);
if n_dropped > 0
    fprintf('Dropped %d rows with NaN DiffscrfNorm or SelectedPost.\n', n_dropped);
end
T = T(keep, :);
T.SelectedPost = logical(T.SelectedPost);

dist    = T.DiffscrfNorm;
in_post = T.SelectedPost;

%% 2. Descriptive statistics (full sample + postop subset)
fprintf('\n==========================================\n');
fprintf('  LOCALIZATION AGREEMENT — Suppl. Fig. 4\n');
fprintf('==========================================\n');
stats = build_stats(dist, in_post);
disp(stats);
writetable(stats, fullfile(outDir, 'suppfig4_statistics.csv'));

% Per-hemisphere sample (transparency)
writetable(T(:, {'Code','Side','SelectedPost','DiffscrfNorm'}), ...
           fullfile(outDir, 'suppfig4_hemispheres.csv'));

%% 3. Sanity checks
n_post    = sum(in_post);
n_other   = sum(~in_post);
med_all   = median(dist);
n_outlier = sum(dist > 3);

fprintf('n subgroups: postop=%d, intraop-only=%d, sum=%d (total=%d)\n', ...
        n_post, n_other, n_post + n_other, numel(dist));
if n_post + n_other ~= numel(dist)
    warning('Sub-cohort sum does not match total — check SelectedPost encoding.');
end
if med_all > 1.5
    warning('supp_fig3: full-sample median = %.2f mm > 1.5 mm (paper reports ~1.0 mm).', med_all);
end
if n_outlier > 0
    fprintf('Note: %d hemisphere(s) with distance > 3 mm — possible localization outliers.\n', n_outlier);
    outlier_rows = T(dist > 3, {'Code','Side','DiffscrfNorm','SelectedPost'});
    disp(outlier_rows);
end

%% 4. Figure
fig = plot_suppfig4_localization(dist, in_post, colPost, colOther);
exportgraphics(fig, fullfile(outDir, 'suppfig4_localization.pdf'), ...
               'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'suppfig4_localization.png'), ...
               'Resolution', 300);

fprintf('\nOutputs written to: %s\n', outDir);


%% ── Local helpers ─────────────────────────────────────────────────────────

function S = build_stats(d, in_post)
groups = {d, d(in_post), d(~in_post)};
names  = {'all', 'postop_cohort', 'intraop_only'};
S = table();
for i = 1:3
    g = groups{i};
    S = [S; table(string(names{i}), numel(g), ...
                  median(g), quantile(g, 0.25), quantile(g, 0.75), ...
                  min(g), max(g), mean(g), std(g), ...
        'VariableNames', {'group','n','median_mm','iqr_lo_mm','iqr_hi_mm', ...
                          'min_mm','max_mm','mean_mm','sd_mm'})]; %#ok<AGROW>
end
end
