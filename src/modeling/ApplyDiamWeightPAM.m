function [wPAM, fibdist] = ApplyDiamWeightPAM(PAM, settings)
% ApplyDiamWeightPAM  Weight PAM across axon diameters using the Firmin histogram.
%
%   OSS-DBS simulates axon activation separately for each discrete axon
%   diameter in Diam_run (2–10 µm).  To obtain a single biologically weighted
%   PAM value per amplitude step, we convolve the per-diameter PAM profiles
%   with the human corticospinal tract axon-diameter distribution.
%
%   ── Firmin et al. 2014 histogram ─────────────────────────────────────
%   Firmin L et al. (2014) measured axon diameter distributions in the
%   internal capsule of human post-mortem tissue (lilac bundle = CST).
%   FirminLilacHistogram.mat contains a 2-column matrix:
%     column 1: upper diameter bin edge [µm]
%     column 2: cumulative fraction of fibres below that edge [%]
%
%   ── Weight computation ────────────────────────────────────────────────
%   diamcutoff (from interpPAMdata) holds the midpoints between consecutive
%   simulated diameter values, e.g. for Diam_run=2:10:
%     diamcutoff = [2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5]
%
%   fibdist_abs(ci) = fraction of fibres with diameter < diamcutoff(ci) [0–100].
%   fibdist = diff([0, fibdist_abs, 100]) / 100
%           = fraction of fibres attributed to each diameter bin.
%   Sum of fibdist equals 1.
%
%   The weighted PAM: wPAM = fibdist × PAM  (1×nDiam times nDiam×n_rows)
%   gives a single row vector of weighted %activation per amplitude step.
%
%   Inputs
%     PAM      - (nDiam × n_rows) matrix from interpPAMdata, already transposed
%                (run_all does: PAM = reshape(PAM, [], s.pamdata.nrun)')
%     settings - must contain:
%                  .pamdata.Diam_run  diameter values used for weighting
%                  .diamcutoff        bin-edge midpoints from interpPAMdata
%                  .npred             total number of predictors (incl. Amplitude)
%                  .namp              number of Amplitude columns (usually 1)
%
%   Outputs
%     wPAM    - (n_rows × nCSTseg) diameter-weighted PAM, reshaped from 1D
%     fibdist - (1 × nDiam+1) weight vector; NaN if only one diameter simulated

if length(settings.pamdata.Diam_run) > 1
    s = load('FirminLilacHistogram.mat');

    % Accumulate cumulative fibre fraction up to each bin-edge midpoint.
    fibdist_abs = zeros(1, length(settings.diamcutoff));
    for ci = 1:length(settings.diamcutoff)
        fibdist_abs(ci) = sum(s.Firminlilachistogram1( ...
            s.Firminlilachistogram1(:, 1) < settings.diamcutoff(ci), 2));
    end

    % Convert cumulative fractions to per-bin weights.
    % Prepend 0 (no fibres below smallest simulated diameter) and
    % append 100 (all remaining fibres assigned to the largest bin).
    fibdist = diff([0, fibdist_abs, 100]) / 100;

    % Weighted sum across diameters → single PAM value per row.
    % fibdist: 1 × nDiam;  PAM: nDiam × n_rows  →  wPAM: 1 × n_rows.
    wPAM    = fibdist * PAM;
    wPAM    = reshape(wPAM, [], settings.npred - settings.namp);
else
    % Single simulated diameter: no weighting needed, just reshape.
    wPAM    = reshape(PAM, [], settings.npred - settings.namp);
    fibdist = nan;
end
end
