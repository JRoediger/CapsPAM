function threshAmp_hat = getinterpresults(ninterp, glme, dattmp, t)
% getinterpresults  Sub-bin threshold estimation by linear predictor interpolation.
%
%   The GLME provides probability estimates at discrete amplitude steps
%   (0.5 mA resolution).  This function refines the threshold estimate by
%   linearly interpolating each predictor between the two amplitude steps
%   that straddle the 50% probability crossing, then recomputing the logit
%   prediction at ninterp=100 intermediate points.
%
%   ── Algorithm ────────────────────────────────────────────────────────
%   1. identthreshold finds the row index (threshind_hat) where yhat first
%      crosses t from below, i.e. the last row with yhat < t and the first
%      with yhat >= t.  Returns the flanking amplitude pair (ampsraw) and the
%      trajectory index (trajind) for those that have a crossing.
%
%   2. For each GLME coefficient k, we linearly interpolate the corresponding
%      predictor column between threshind_hat and threshind_hat+1 across
%      ninterp steps.  Interaction terms (name contains ':') are handled by
%      multiplying the two component columns at each interpolated point.
%
%   3. The interpolated predictor matrix (npred × ninterp × ntraj) is
%      vectorised and the GLME linear predictor is computed as a matrix
%      multiply: coeffvec × interpdata, then converted to probability via
%      the logistic function.
%
%   4. The interpolated probability profile is searched for its closest
%      approach to t.  The threshold amplitude is the corresponding
%      interpolated amplitude value.
%
%   Trajectories with no crossing (probability never reaches t) retain
%   the NaN initialisation of ampsraw, yielding NaN threshold.
%
%   Inputs
%     ninterp - number of interpolation steps between flanking amplitudes
%     glme    - fitted GeneralizedLinearMixedModel from fitglme
%     dattmp  - test data table with yhat column (probabilities), must be
%               sorted as 14-row amplitude blocks (one block per trajectory)
%     t       - probability threshold (0.5)
%
%   Output
%     threshAmp_hat - (ntraj × 1) estimated threshold [mA]

[ampsraw, threshind_hat, trajind] = identthreshold(dattmp.yhat, dattmp.Amplitude, t);

npred = length(glme.CoefficientNames);
ndat  = height(dattmp) / 14;

% interpdata: npred × ninterp × ntraj.  Axis 1 = coefficient, axis 2 = interpolation
% steps, axis 3 = trajectory.  Trajectories without a crossing keep NaN.
interpdata = nan(npred, ninterp, ndat);
coeffvec   = [];

for k = 1:npred
    if k == 1
        % Intercept: constant 1 at all interpolation points.
        interpdata(k, :, :) = ones(1, ninterp, ndat);
        coeffvec = glme.Coefficients.Estimate(k);
    else
        bounds = nan(2, ndat);
        separator = find(glme.CoefficientNames{k} == ':');   % interaction term?

        if isempty(separator)
            % Simple predictor: look up the column directly.
            bounds(1, trajind) = dattmp.(glme.CoefficientNames{k})(threshind_hat);
            bounds(2, trajind) = dattmp.(glme.CoefficientNames{k})(threshind_hat + 1);
        else
            % Interaction term A:B → multiply A and B at each flanking row.
            str1 = glme.CoefficientNames{k}(1:separator - 1);
            str2 = glme.CoefficientNames{k}(separator + 1:end);
            bounds(1, trajind) = dattmp.(str1)(threshind_hat) .* dattmp.(str2)(threshind_hat);
            bounds(2, trajind) = dattmp.(str1)(threshind_hat + 1) .* dattmp.(str2)(threshind_hat + 1);
        end

        % Linearly interpolate the predictor value across ninterp steps.
        for u = 1:length(trajind)
            interpdata(k, :, u) = linspace(bounds(1, u), bounds(2, u), ninterp);
        end
        coeffvec = [coeffvec, glme.Coefficients.Estimate(k)]; %#ok<AGROW>
    end
end

% Compute linear predictor (log-odds) and convert to probability.
interpdata       = reshape(interpdata, npred, ninterp * ndat);
interppred_log   = coeffvec * interpdata;
interppred_prob  = logit2prob(interppred_log);
interppred_prob  = reshape(interppred_prob, ninterp, ndat);

% Find the interpolation step closest to the threshold probability t.
[~, pind] = min(abs(interppred_prob - t));

% Map interpolation step index back to amplitude.
% ampsraw(:,1) = lower flanking amplitude, diff = step size (0.5 mA).
% pind/ninterp gives the fractional position within the step.
threshAmp_hat = ampsraw(:, 1) + diff(ampsraw, 1, 2) .* pind' / ninterp;

end


function [allamps, threshind_hat, trajind] = identthreshold(ybool, amps, t)
% identthreshold  Find the amplitude-step index where yhat first crosses t.
%
%   Returns the flanking amplitude pair and the row index of the crossing
%   for trajectories that cross t within the simulated amplitude range.
%   Trajectories with no crossing or with multiple crossings (which can occur
%   when a predictor has a non-monotone effect) retain NaN / the first crossing.

ndat    = length(ybool) / 14;
allamps = nan(ndat, 2);

yhat_bool             = reshape(ybool > t, 14, []);
[threshtmp, trajind]  = find(diff(yhat_bool) == 1);   % rows where yhat crosses t

% If multiple crossings exist, keep only the first (lowest amplitude).
[trajind, ii] = unique(trajind, 'stable');
threshtmp     = threshtmp(ii);

threshind_hat        = sub2ind(size(yhat_bool), threshtmp, trajind);
allamps(trajind, 1)  = amps(threshind_hat);       % amplitude just below crossing
allamps(trajind, 2)  = amps(threshind_hat + 1);   % amplitude at/above crossing

end
