function output = warp_points_classic_ants(patpath, points_ras, useinverse)
% WARP_POINTS_CLASSIC_ANTS  Warp points via ANTs antsApplyTransformsToPoints
% for a CLASSIC (pre-BIDS) Lead-DBS patient folder.
%
%   output = warp_points_classic_ants(patpath, points_ras, useinverse)
%
%   patpath    - classic Lead-DBS patient folder (contains ea_prefs-resolved
%                glanatComposite.nii.gz / glanatInverseComposite.nii.gz)
%   points_ras - [Nx3] points in RAS mm (standard neuroimaging convention,
%                matching MNI coordinates elsewhere in this project)
%   useinverse - logical (default false). false = MNI -> native (validated:
%                reproduces warp_tracts_to_native.m / reco.scrf to ~3 micron
%                precision on a patient with both a BIDS and classic folder
%                -- see project memory). true = native -> MNI.
%
%   Output is [Nx3] warped points, RAS mm.
%
%   Adapted from D:\StimFit_v2\Helpers\ea_ants_apply_transforms_to_points_classic.m,
%   which is only usable as-is from ITS OWN folder (antsApplyTransformsToPoints.exe
%   lives next to it there, but doesn't exist in that folder on this machine).
%   This version points directly at the executable bundled with the Lead-DBS
%   installation instead, and handles the RAS<->LPS flip ANTs requires
%   internally (callers pass/receive RAS, matching MNI/reco.scrf elsewhere).

if nargin < 3 || isempty(useinverse)
    useinverse = false;
end

% This older Lead-DBS code path expects char, not MATLAB string -- coerce
% defensively so callers passing either type work correctly.
patpath = char(patpath);
directory = fullfile(patpath, filesep);
lps = @(a) [-a(:,1), -a(:,2), a(:,3)];   % RAS -> LPS, and its own inverse

istr = '';
if useinverse
    istr = 'Inverse';
end

options.prefs = ea_prefs(fileparts(directory));
[~, glprebase] = fileparts(options.prefs.gprenii);
[~, lprebase]  = fileparts(options.prefs.prenii);

% Some classic folders store transforms under the raw (non-'gl') prefix;
% normalise to the 'gl' affix expected below (mirrors the original function).
try
    if isfile([directory, lprebase, 'Composite', ea_getantstransformext(directory)])
        movefile([directory, lprebase, 'Composite', ea_getantstransformext(directory)], ...
                 [directory, glprebase, 'Composite', ea_getantstransformext(directory)]);
        movefile([directory, lprebase, 'InverseComposite', ea_getantstransformext(directory)], ...
                 [directory, glprebase, 'InverseComposite', ea_getantstransformext(directory)]);
    end
end %#ok<TRYNC>

compositeFile = [directory, glprebase, istr, 'Composite', ea_getantstransformext(directory)];
if ~isfile(compositeFile)
    error('warp_points_classic_ants:noTransform', 'Transform file not found: %s', compositeFile);
end
tstring = [' -t [', ea_path_helper(compositeFile), ',0]'];

ea_libs_helper;

exeDir = fullfile(fileparts(which('ea_ants_apply_transforms_to_points')), filesep);
if ispc
    applyTransformsToPoints = ea_path_helper([exeDir, 'antsApplyTransformsToPoints.exe']);
else
    applyTransformsToPoints = ea_path_helper([exeDir, 'antsApplyTransformsToPoints.', computer('arch')]);
end

uuid = ea_generate_uuid;
inFile  = [directory, 'tmpin_',  uuid, '.csv'];
outFile = [directory, 'tmpout_', uuid, '.csv'];

cmd = [applyTransformsToPoints, ...
    ' --dimensionality 3 --precision 0', ...
    ' --input ',  ea_path_helper(inFile), ...
    ' --output ', ea_path_helper(outFile), ...
    tstring];

points_lps = lps(points_ras);
fid = fopen(inFile, 'w');
fprintf(fid, 'x,y,z,t \n');
fprintf(fid, '%.9f, %.9f, %.9f, 0\n', points_lps');
fclose(fid);

if ispc
    system(cmd);
else
    system(['bash -c "', cmd, '"']);
end

fid = fopen(outFile);
C = textscan(fid, '%f %f %f %f', 'CommentStyle', '#', 'Delimiter', ',', 'HeaderLines', 1);
fclose(fid);
output_lps = cell2mat(C(1:3));
output = lps(output_lps);

delete(inFile);
delete(outFile);
end
