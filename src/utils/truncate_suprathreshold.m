function clin_trunc = truncate_suprathreshold(clin)
% truncate_suprathreshold  Discrete-time hazard reframing of the binary outcome.
%
%   The paper's default outcome coding (see loadpamdata.m / addclindata_post.m)
%   marks every amplitude step at or above a responder's observed threshold as
%   ClinAny=1, reflecting the physiological assumption that a stimulation-
%   induced contraction, once elicited, persists at higher amplitudes (matching
%   both cohorts' testing protocols, which stop ramping upon the first observed
%   contraction — Methods 4.2, 4.3). Only the crossing amplitude itself was
%   ever independently tested; steps above it are an extrapolation, not an
%   observation.
%
%   This function derives the more conservative "hazard" / "actually observed
%   responses only" coding used as a sensitivity analysis: for each 14-row
%   trajectory block, the first ClinAny==1 row (the true crossing amplitude)
%   is kept as the single positive observation; every row above it is set to
%   NaN (untested — censored), reusing exactly the same NaN-exclusion
%   mechanism already used elsewhere for mA_max non-responder censoring.
%   Rows below the crossing, and trajectories with no crossing at all
%   (non-responders), are left unchanged.
%
%   The 14-rows-per-trajectory table shape is preserved (values become NaN,
%   rows are never deleted), so this can be applied as a drop-in replacement
%   for data.ClinAny without touching any downstream reshape(...,14,[]) or
%   1:14:end indexing (loadpamdata.m, run_looAnalysis.m, getinterpresults.m,
%   run_all.m and the supp_table2_*.m scripts all rely on this fixed shape).
%
%   Usage (see settings.truncate in loadpamdata.m):
%     data.ClinAny = truncate_suprathreshold(data.ClinAny);
%
%   Input / output
%     clin       - (14*ntraj x 1) binary ClinAny column
%     clin_trunc - same shape, suprathreshold rows replaced with NaN

clin_mat = reshape(clin, 14, []);
for j = 1:size(clin_mat, 2)
    idx1 = find(clin_mat(:, j) == 1, 1, 'first');
    if ~isempty(idx1) && idx1 < 14
        clin_mat(idx1+1:14, j) = nan;
    end
end
clin_trunc = clin_mat(:);
end
