function probs = logit2prob(logs)
% logit2prob  Inverse logit: probability from log-odds.
%
%   probs = logit2prob(logs)
%
% Vendored into CapsPAM on 28 Oct 2026 (Stage B, approved by J. Roediger) from
% D:\StimFit_v2\Helpers\logit2prob.m (StimFit v2, J. Roediger), unchanged. It is
% called by src/prediction/getinterpresults.m inside every LOOCV fold and by
% src/figures/plotprobprofiles_new.m; without this file run_all.m only works on
% machines that have StimFit on the MATLAB path.
    odds = exp(logs);
    probs = odds./(1+odds);
end
