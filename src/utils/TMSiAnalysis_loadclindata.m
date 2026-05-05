function clindata = TMSiAnalysis_loadclindata(patient, pth)
% TMSiAnalysis_loadclindata  Read CRF Excel for one patient, standardise columns.
%
%   patient - patient code string (matches folder and file name)
%   pth     - root directory containing one sub-folder per patient

clindata = readtable(fullfile(pth, patient, ['CRF_', patient, '.xlsx']), ...
    'Sheet', 'HFS', 'Range', 'C4:P20', 'VariableNamingRule', 'preserve');
clindata(:, [4, 7]) = [];
clindata.Properties.VariableNames = { ...
    'Order', 'Contact', 'Hemisphere', 'mA_nonLimiting', 'Type_nonLimiting', ...
    'mA_max', 'Type', 'somat', 'bodySide', ...
    'mA_thresh_clinany', 'mA_thresh_EMG_HFSany', 'mA_thresh_EMG_EPany'};

siderand_code_tmp = strcmp(clindata.Hemisphere, 'li');

if sum(siderand_code_tmp) ~= 8 || sum(~siderand_code_tmp) ~= 8
    error('TMSiAnalysis_loadclindata: expected 8 contacts per hemisphere for %s; found %d left, %d right.', ...
          patient, sum(siderand_code_tmp), sum(~siderand_code_tmp));
end

clindata.siderand_code = clindata.Contact + siderand_code_tmp * 8;
clindata = sortrows(clindata, 'siderand_code');

clindata.Hemisphere = categorical(clindata.Hemisphere);
clindata.Hemisphere(clindata.Hemisphere == 're') = 'right';
clindata.Hemisphere(clindata.Hemisphere == 'li') = 'left';
end
