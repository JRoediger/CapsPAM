% fig5_mapping_slices.m  —  Figure 5 inset panels: PLIC segments colour-coded by
% back-projected model coefficients (red) and by mean fiber activation (blue),
% shown as an axial meso slice at the level of the subthalamic nucleus
% (see src/figures/make_mapping_slices.m for the scene construction).
%
% Values are read from results/fig5_mapping/fig5_statistics_postop.csv (written by
% scripts/fig5_mapping.m).
%
% Outputs (results/fig5_mapping/): fig5_slice_coefficients_z<k>.{png,pdf}
%                          fig5_slice_activation_z<k>.{png,pdf}   (k = |z|)
%
% Usage:  run setupPath; run scripts/fig4_mapping_slices

clearvars;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
outDir = fullfile(repoRoot, 'results', 'fig5_mapping');
Z_PLANES = -6;   % axial slice level(s) (MNI z, mm); -6 reproduces the submitted inset; e.g. [-4 -6 -8] to compare

Tst = readtable(fullfile(outDir, 'fig5_statistics_postop.csv'));
make_mapping_slices(Tst.coefficient, Tst.mean_activation_pct, outDir, 'fig4', Z_PLANES);
