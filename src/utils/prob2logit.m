function logit = prob2logit(probs)
% prob2logit  Logit: log-odds from probability.
%
%   logit = prob2logit(probs)
%
% Vendored into CapsPAM on 28 Oct 2026 (Stage B, approved by J. Roediger) from
% D:\StimFit_v2\Helpers\prob2logit.m (StimFit v2, J. Roediger), unchanged. Used by
% src/figures/plotprobprofiles_new.m (Fig. 3a) and plotprobprofiles_wrapper_all.m.
    logit = log(probs./(1-probs));
end
