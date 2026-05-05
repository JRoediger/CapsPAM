% setupPath  Add all src/ subfolders to the MATLAB path.
%   Run this once per session from the repo root before any other script.
repoRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(repoRoot, 'scripts'));
addpath(fullfile(repoRoot, 'src', 'modeling'));
addpath(fullfile(repoRoot, 'src', 'prediction'));
addpath(fullfile(repoRoot, 'src', 'evaluation'));
addpath(fullfile(repoRoot, 'src', 'mapping'));
addpath(fullfile(repoRoot, 'src', 'figures'));
addpath(fullfile(repoRoot, 'src', 'utils'));
addpath(fullfile(repoRoot, 'reference_data'));   % PatTable_intraop, PatOverview_final, FirminLilacHistogram
fprintf('Path configured. Repo root: %s\n', repoRoot);
