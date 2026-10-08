% probe_postop_efields.m -- format/equivalence probe for the postop E-field sets.
% Answers: (a) what format are the newly extracted desc-C postop files in,
% (b) is EFields_homogeneous_16082026/postop_extracted the same solve as the
% earlier EFields_OSS_homogeneous_postop_5mA export (which already has a
% fiber_max checkpoint), so we know whether to re-extract or reuse.
clearvars; clc;
EF = 'F:\IC-PAM\OGER_Analyse\Data\Efields';
sets = { ...
    'GM_fixed  postop', fullfile(EF,'EFields_homogeneous_16082026','postop_extracted'); ...
    'synthseg  postop', fullfile(EF,'EFields_synthseg','postop_extracted'); ...
    'SPM       postop', fullfile(EF,'EFields_SPM','postop_extracted')};

for k = 1:size(sets,1)
    d = dir(fullfile(sets{k,2}, '*desc-C1.nii'));
    f = fullfile(d(1).folder, d(1).name);
    info = niftiinfo(f); img = niftiread(info);
    fprintf('\n=== %s ===\n  %s\n', sets{k,1}, d(1).name);
    fprintf('  size=%s class=%s slope=%g inter=%g\n', mat2str(info.ImageSize), class(img), ...
        info.MultiplicativeScaling, info.AdditiveOffset);
    fprintf('  voxel=%s  center(world)=%s\n', mat2str(info.PixelDimensions,3), ...
        mat2str(round((info.Transform.T' * [info.ImageSize(1:3)/2 1]')',2)));
    v = double(img); if info.MultiplicativeScaling~=0, v = v*info.MultiplicativeScaling + info.AdditiveOffset; end
    if ndims(v)==4 && size(v,4)>=3
        mag = sqrt(sum(v(:,:,:,1:3).^2,4));
        fprintf('  3-channel -> magnitude: max=%.4f  p99=%.4f\n', max(mag(:)), prctile(mag(:),99));
    else
        fprintf('  single-channel: max=%.4f  p99=%.4f\n', max(v(:)), prctile(v(:),99));
    end
end

% --- the equivalence check for homogeneous postop ---
oss = fullfile(EF,'EFields_OSS_homogeneous_postop_5mA');
d = dir(fullfile(sets{1,2},'*desc-C1.nii')); nm = d(1).name;
tok = regexp(nm,'^(sub-[^_]+)_sim-4D_efield_model-ossdbs_hemi-([LR])_desc-C(\d)','tokens','once');
cand = fullfile(oss, sprintf('%s_hemi-%s_contact-%s_amp-5.0mA_efield_native.nii', tok{1}, tok{2}, tok{3}));
fprintf('\n=== homogeneous equivalence check ===\n  new: %s\n  old: %s\n', nm, cand);
if ~isfile(cand)
    fprintf('  OLD FILE NOT FOUND -> cannot compare\n');
else
    i1 = niftiinfo(fullfile(d(1).folder,nm)); a1 = double(niftiread(i1));
    if i1.MultiplicativeScaling~=0, a1 = a1*i1.MultiplicativeScaling + i1.AdditiveOffset; end
    m1 = sqrt(sum(a1(:,:,:,1:3).^2,4));
    i2 = niftiinfo(cand); a2 = double(niftiread(i2));
    if i2.MultiplicativeScaling~=0, a2 = a2*i2.MultiplicativeScaling + i2.AdditiveOffset; end
    if ndims(a2)==4 && size(a2,4)>=3, m2 = sqrt(sum(a2(:,:,:,1:3).^2,4)); else, m2 = a2; end
    fprintf('  new: size=%s  max=%.4f\n', mat2str(size(m1)), max(m1(:)));
    fprintf('  old: size=%s  max=%.4f\n', mat2str(size(m2)), max(m2(:)));
    fprintf('  affine equal: %d\n', isequal(round(i1.Transform.T,3), round(i2.Transform.T,3)));
    if isequal(size(m1), size(m2))
        r = corr(m1(:), m2(:));
        fprintf('  voxelwise corr=%.6f   ratio(max)=%.4f\n', r, max(m2(:))/max(m1(:)));
    else
        fprintf('  DIFFERENT GRIDS -> different export, not directly comparable\n');
    end
end
fprintf('\nprobe done\n');
