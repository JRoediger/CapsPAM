function [prob, threshold] = predict_intraop(wPAM, amplitude, model)
% predict_intraop  Predict intraoperative side-effect threshold.
%
%   Thin wrapper around predict_core with cond = 0 (intraop).
%   See predict_core for full input/output documentation.

[prob, threshold] = predict_core(wPAM, amplitude, model, 0);
end
