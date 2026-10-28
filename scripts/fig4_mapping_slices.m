% fig4_mapping_slices.m  —  Figure 4 inset panels: PLIC segments colour-coded by
% back-projected model coefficients (red) and by mean fiber activation (blue),
% shown as an axial meso slice at the level of the subthalamic nucleus
% (see src/figures/make_mapping_slices.m for the scene construction).
%
% Values are read from results/fig4/fig4_statistics_postop.csv (written by
% scripts/fig4_panels.m).
%
% Outputs (results/fig4/): fig4_slice_coefficients_z<k>.{png,pdf}
%                          fig4_slice_activation_z<k>.{png,pdf}   (k = |z|)
%
% Usage:  run setupPath; run scripts/fig4_mapping_slices

clearvars;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
outDir = fullfile(repoRoot, 'results', 'fig4');
Z_PLANES = -6;   % axial slice level(s) (MNI z, mm); -6 reproduces the submitted inset; e.g. [-4 -6 -8] to compare

Tst = readtable(fullfile(outDir, 'fig4_statistics_postop.csv'));
make_mapping_slices(Tst.coefficient, Tst.mean_activation_pct, outDir, 'fig4', Z_PLANES);
