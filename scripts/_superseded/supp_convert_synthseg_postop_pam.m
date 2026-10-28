% supp_convert_synthseg_postop_pam.m
%
% Converts the SynthSeg postop PAM delivery (SynthSeg_CC4_Sahin_CST_push_*.mat,
% 2464 x 14: keys + CSTd_1..10) into the 31-column PostOP_PA schema the
% pipeline expects, as PostOP_PA_CC4_SynthSeg_<diam>.mat -- the same conversion
% previously done for the homogeneous delivery (GM_CC4_Sahin_CST_push ->
% PostOP_PA_CC4_GM_homogeneous_*).
%
% Method: use the already-converted PostOP_PA_CC4_GM_homogeneous_<diam>.mat as
% a structural template (identical keys, row order and row count, verified
% below) and overwrite only CSTd_1..10. The 17 other-pathway columns stay NaN
% placeholders -- this CST-only simulation does not compute them; they exist
% purely so the table matches the schema loadpamdata expects.
%
% Note: postop rows are NOT filtered for all-NaN here. Postop legitimately has
% partial per-row NaN within a trajectory (untested amplitude steps) and the
% fixed 14-rows-per-trajectory block structure is load-bearing downstream.

clearvars; clc;
P    = 'F:\IC-PAM\OGER_Analyse\Data\KB_processed\PAM';
src  = fullfile(P, 'SynthSeg_CC4_Sahin_CST_push_postOp');
segCols = [arrayfun(@(k) sprintf('CSTd_%d', k), 1:10, 'UniformOutput', false)];

for d = 2:10
    A = load(fullfile(src, sprintf('SynthSeg_CC4_Sahin_CST_push_%d.mat', d)));
    fa = fieldnames(A); TS = A.(fa{1});
    B = load(fullfile(P, sprintf('PostOP_PA_CC4_GM_homogeneous_%d.mat', d)));
    fb = fieldnames(B); TT = B.(fb{1});

    assert(height(TS) == height(TT), 'row count mismatch at diam %d', d);
    keyS = string(TS.Code)+"|"+string(TS.Side)+"|"+string(TS.Contact)+"|"+string(TS.Amplitude);
    keyT = string(TT.Code)+"|"+string(TT.Side)+"|"+string(TT.Contact)+"|"+string(TT.Amplitude);
    nMis = sum(keyS ~= keyT);
    assert(nMis == 0, 'key mismatch in %d rows at diam %d', nMis, d);

    PatientsPostOP_PA = TT;
    for k = 1:numel(segCols)
        PatientsPostOP_PA.(segCols{k}) = TS.(segCols{k});
    end
    out = fullfile(P, sprintf('PostOP_PA_CC4_SynthSeg_%d.mat', d));
    save(out, 'PatientsPostOP_PA');
    fprintf('diam %2d: %d rows, keys verified, CSTd replaced -> %s\n', ...
        d, height(PatientsPostOP_PA), out);
end
fprintf('\nSynthSeg postop PAM conversion done\n');
