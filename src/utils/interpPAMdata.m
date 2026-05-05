function [PAM, settings] = interpPAMdata(PAMload, settings)
% interpPAMdata  Interpolate PAM profiles across the axon-diameter grid.
%
%   OSS-DBS computes axon activation at discrete simulated diameters listed
%   in settings.pamdata.Diam_load (e.g. integers 2–10 µm).  This function
%   resamples those profiles onto settings.pamdata.Diam_run (here identical to
%   Diam_load, but the separation allows a finer run grid if needed) using
%   the interpolation method in settings.pamdata.interp ('linear').
%
%   ── Input shape ──────────────────────────────────────────────────────
%   PAMload is the raw (n_rows × npred × nDiamLoad) array from loadpamdata.
%   It is first reshaped to (n_rows*npred × nDiamLoad)', giving
%   (nDiamLoad × n_rows*npred) so that interp1 operates along the diameter
%   axis (first dimension = independent variable).
%
%   ── Output clipping ──────────────────────────────────────────────────
%   PAM values represent percentage of axons activated [0–100%].  Interpolated
%   values are clipped to this range (extrapolation can produce small negatives
%   or values slightly above 100 near the diameter boundaries).
%
%   ── diamcutoff ───────────────────────────────────────────────────────
%   diamcutoff holds the midpoints between consecutive Diam_run values.
%   These serve as bin boundaries when computing the Firmin histogram weights
%   in ApplyDiamWeightPAM: all fibres between diamcutoff(ci-1) and
%   diamcutoff(ci) are attributed to Diam_run(ci).
%   movmean with 'discard' endpoints gives [midpoint(d1,d2), midpoint(d2,d3), …]
%   which has length nDiam-1, matching the number of interior boundaries.
%
%   Inputs
%     PAMload   - (n_rows × npred × nDiamLoad) PAM array from loadpamdata
%     settings  - must contain .pamdata.{Diam_load, Diam_run, interp, CC}
%                 and .mdl.predictor (used to count Amplitude columns)
%
%   Outputs
%     PAM      - (n_rows × nCSTseg × nDiamRun) interpolated PAM array
%     settings - augmented with .namp, .pamdata.nload, .pamdata.nrun, .diamcutoff

settings.pamdata.nload = length(settings.pamdata.Diam_load);
settings.pamdata.nrun  = length(settings.pamdata.Diam_run);

% Reshape to (nDiamLoad × n_rows*npred) so interp1 acts along the diameter axis.
PAMload   = reshape(PAMload, [], settings.pamdata.nload)';
PAMinterp = interp1(settings.pamdata.Diam_load, PAMload, settings.pamdata.Diam_run, ...
                    settings.pamdata.interp, 'extrap');

% Clip to valid range.
PAMinterp(PAMinterp > 100) = 100;
PAMinterp(PAMinterp < 0)   = 0;

% namp: number of 'Amplitude' entries in the predictor list.
% The Amplitude column is not a PAM feature and was stripped from allpams in
% loadpamdata, but settings.namp is used downstream by ApplyDiamWeightPAM to
% size the reshape correctly.
settings.namp = sum(strcmp(settings.mdl.predictor, 'Amplitude'));

% Restore to (n_rows × nCSTseg × nDiamRun).
PAM = reshape(PAMinterp', [], settings.npred - settings.namp, settings.pamdata.nrun);

% Diameter bin-edge midpoints for Firmin histogram weighting.
settings.diamcutoff = movmean(settings.pamdata.Diam_run, 2, 'Endpoints', 'discard');
end
