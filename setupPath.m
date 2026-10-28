% setupPath  Add CapsPAM to the MATLAB path for the current session.
%   Run once per session from the repo root (or let any script run it: every
%   script calls run(fullfile(repoRoot, 'setupPath')) itself). Nothing is saved
%   to the MATLAB path file.
repoRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(repoRoot, 'config'));                      % data_paths.m
addpath(fullfile(repoRoot, 'src', 'modeling'));
addpath(fullfile(repoRoot, 'src', 'prediction'));
addpath(fullfile(repoRoot, 'src', 'evaluation'));
addpath(fullfile(repoRoot, 'src', 'mapping'));
addpath(fullfile(repoRoot, 'src', 'figures'));
addpath(fullfile(repoRoot, 'src', 'utils'));
for sub = {'main', 'features', 'captures', 'bootstrap', 'figures', 'tables', 'sensitivity'}
    addpath(fullfile(repoRoot, 'scripts', sub{1}));
end
addpath(fullfile(repoRoot, 'tests'));
addpath(fullfile(repoRoot, 'models'));                      % trained_model.mat
addpath(fullfile(repoRoot, 'reference_data'));              % FirminLilacHistogram.mat + cohort files (DTA)
fprintf('Path configured. Repo root: %s\n', repoRoot);
