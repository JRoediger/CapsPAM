function [prob, threshold] = predict_postop(wPAM, amplitude, model)
% predict_postop  Predict postoperative side-effect threshold.
%
%   Thin wrapper around predict_core with cond = 1 (postop).
%   See predict_core for full input/output documentation.

[prob, threshold] = predict_core(wPAM, amplitude, model, 1);
end
