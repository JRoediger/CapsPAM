function [pdf_val, cdf_val, samples, a, b] = axon_distribution(x, n)
% axon_distribution  Gamma distribution fit for human CST axon diameters.
%
%   Parameters from Firmin et al. (2014): shape a = 0.474, scale b = 7.235.
%
%   x        - values at which to evaluate PDF/CDF (empty to skip)
%   n        - number of random samples to draw (empty to skip)
%   a, b     - fitted Gamma shape and scale parameters

    if nargin < 1 || isempty(x), x = []; end
    if nargin < 2 || isempty(n), n = []; end

    a = 0.474057194851879;   % shape
    b = 7.23532667581746;    % scale

    if ~isempty(x)
        pdf_val = gampdf(x, a, b);
        cdf_val = gamcdf(x, a, b);
    else
        pdf_val = [];
        cdf_val = [];
    end

    if ~isempty(n)
        samples = gamrnd(a, b, [n, 1]);
    else
        samples = [];
    end
end
