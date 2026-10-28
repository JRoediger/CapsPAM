function out = data_paths(field)
% data_paths  Machine-specific locations of the cohort data (not redistributed).
%
%   P = data_paths()          returns a struct with every root
%   v = data_paths('bids_root') returns one field
%
% CapsPAM ships no patient data (see README "Data availability"). After the
% data transfer agreement, point the entries below at your copies and every
% script finds them through this one file. Nothing else in the repository
% contains a drive letter.
%
% The first two entries are enough for scripts/main/run_all.m and all table and
% figure scripts that start from the pre-computed PAM tables. The remaining
% entries are needed only to re-extract the ablation features (distance, VTA,
% electric field, electrode rotation) from the Lead-DBS reconstructions and
% OSS-DBS field solutions, and for the interactive scene figures.

P = struct();

% Root of the cohort data folder (PAM tables, clinical research forms,
% E-field solutions, PLIC tract files). Layout expected below it:
%   KB_processed/PAM/      IntraOP_PA_CC4_comb_<d>.mat, PostOP_PA_CC4_comb_<d>.mat (d = 2..10)
%   Ephys/TMSi/<code>/     CRF_<code>.xlsx (postoperative clinical research forms)
%   Efields/               EFields_SPM/, EFields_synthseg/, EFields_homogeneous_16082026/
%   AysuTract/             PLIC segment files (Sahin_CST)
%   ICPAM_EphysData_SDrive/ALL_Overview_Of_patients.xlsx (Table 1 demographics)
P.DATA_ROOT = 'F:\IC-PAM\OGER_Analyse\Data';

% Lead-DBS BIDS derivatives of the postoperative cohort (reconstructions,
% normalisation transforms):  <bids_root>/sub-<code>/
P.bids_root = 'G:\ICPAMv3backup\derivatives\leaddbs';

% Classic (pre-BIDS) Lead-DBS patient folders for patients without a BIDS entry
P.lokas_root = fullfile(P.DATA_ROOT, 'Imaging', 'Lokas');

% PLIC segment tract files in MNI space (Seg_I..Seg_X, Sahin et al.)
P.plic_dir = fullfile(P.DATA_ROOT, 'AysuTract', 'Sahin_CST', 'Sahin_CST');
P.tract_dir = fullfile(P.DATA_ROOT, 'AysuTract');

% Intraoperative electrode coordinates (frame-based) and MNI coordinates of
% the intraoperative stimulation sites (Suppl. Fig. 2)
P.intraop_xlsx = 'C:\Users\jan-r\Dropbox\IC_PAM\Data_Mario\Intraop_Data.xlsx';
P.intraop_mni_coords = 'G:\ICPAMv3backup\Code\stuff.mat';

if nargin == 0
    out = P;
else
    if ~isfield(P, field)
        error('data_paths:unknownField', 'Unknown data path "%s". Known: %s', field, strjoin(fieldnames(P)', ', '));
    end
    out = P.(field);
end
end
