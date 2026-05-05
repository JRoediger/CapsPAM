function patients = get_postop_cohort_patients(pam_root, CC)
% get_postop_cohort_patients  Postop cohort patient list.
%
%   patients = get_postop_cohort_patients(pam_root)         % CC = 4
%   patients = get_postop_cohort_patients(pam_root, CC)
%
%   pam_root : folder containing PostOP_PA_CC<CC>_comb_*.mat files.
%   CC       : contact configuration (default 4, paper config).

if nargin < 2 || isempty(CC), CC = 4; end

f = fullfile(pam_root, sprintf('PostOP_PA_CC%d_comb_2.mat', CC));
s = load(f);
patients = string(unique(s.PatientsPostOP_PA.Code, 'stable'));

filt_file = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
                     'reference_data', 'postop_cohort_filter.txt');
if exist(filt_file, 'file')
    lines = strtrim(readlines(filt_file));
    keep  = strlength(lines) > 0 & ~startsWith(lines, '#');
    if any(keep), patients = setdiff(patients, lines(keep), 'stable'); end
end
end
