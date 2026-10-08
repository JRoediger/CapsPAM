% Compare field magnitude distributions between the known-1.0mA intraop
% GM_fixed cache and the new postop desc-C sets, to infer the postop
% reference current (the desc-C filenames carry no amplitude marker).
clearvars; clc;
EF = 'F:\IC-PAM\OGER_Analyse\Data\Efields';
function s = summ(f)
    i = niftiinfo(f); img = niftiread(i);
    sl = i.raw.scl_slope; if sl==0, sl=1; end
    m = sl*sqrt(double(img(:,:,:,1)).^2+double(img(:,:,:,2)).^2+double(img(:,:,:,3)).^2);
    s = [max(m(:)) prctile(m(:),99.9) prctile(m(:),99) median(m(:))];
end
d = dir(fullfile(EF,'EFields_homogeneous_16082026','efields_intraop_GM_fixed','*','*_1.0Z_*.nii'));
fprintf('intraop GM_fixed (known 1.0 mA), %d files sampled:\n', min(6,numel(d)));
A=[]; for k=1:min(6,numel(d)), A(k,:)=summ(fullfile(d(k).folder,d(k).name)); end
fprintf('  max=%.1f  p99.9=%.1f  p99=%.1f  median=%.3f   (V/m, medians over files)\n', median(A,1));
for nm = {'EFields_homogeneous_16082026','EFields_synthseg','EFields_SPM'}
    dd = dir(fullfile(EF,nm{1},'postop_extracted','*desc-C*.nii'));
    sel = round(linspace(1,numel(dd),6));
    B=[]; for k=1:numel(sel), B(k,:)=summ(fullfile(dd(sel(k)).folder,dd(sel(k)).name)); end
    fprintf('%-30s postop, %d files: max=%.1f  p99.9=%.1f  p99=%.1f  median=%.3f\n', ...
        nm{1}, numel(sel), median(B,1));
end
