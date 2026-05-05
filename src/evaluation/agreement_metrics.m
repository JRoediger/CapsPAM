function M = agreement_metrics(x, y, alpha)
% agreement_metrics  Inter-modality agreement statistics for paired measurements.
%
%   x, y : N × 1 paired threshold values (same units, e.g. mA).
%          NaN or Inf entries are removed pairwise before computing metrics.
%   alpha: two-sided confidence level (default 0.05 → 95% CIs).
%
%   Returns struct M with:
%     .n                       number of pairs used
%     .mean_x, .mean_y, .sd_x, .sd_y, .median_x, .median_y, .iqr_x, .iqr_y
%     .min_x, .max_x, .min_y, .max_y
%     .ICC, .ICC_lo, .ICC_hi   two-way random-effects, absolute agreement,
%                              single measurement (McGraw & Wong 1996, ICC(A,1))
%     .bias, .bias_lo, .bias_hi, .bias_p
%                              mean(y - x) with 95% CI and one-sample t-test vs. 0
%                              (Bland-Altman convention: y is reference here)
%     .sd_diff                 SD of paired differences
%     .loa_lo, .loa_hi         bias ± 1.96 * SD limits of agreement
%     .loa_lo_ci, .loa_hi_ci   95% CIs of each limit (Bland 1986 approximation)
%     .r, .r_lo, .r_hi, .r_p   Pearson correlation + Fisher-z 95% CI

if nargin < 3 || isempty(alpha), alpha = 0.05; end

x = x(:);  y = y(:);
keep = isfinite(x) & isfinite(y);
x = x(keep);  y = y(keep);

n = numel(x);
M.n = n;
if n < 3
    warning('agreement_metrics: fewer than 3 complete pairs — returning NaNs.');
    M = fillNaN(M);
    return
end

%% Descriptives
M.mean_x  = mean(x);   M.mean_y  = mean(y);
M.sd_x    = std(x);    M.sd_y    = std(y);
M.median_x = median(x); M.median_y = median(y);
M.iqr_x    = iqr(x);    M.iqr_y    = iqr(y);
M.min_x    = min(x);    M.max_x    = max(x);
M.min_y    = min(y);    M.max_y    = max(y);

%% ICC(A,1) — two-way random effects, absolute agreement, single measurement
%   Y is an N×k matrix of observations (rows = subjects, cols = raters/methods)
k = 2;
Y = [x, y];
grand     = mean(Y(:));
row_mean  = mean(Y, 2);
col_mean  = mean(Y, 1);

SS_R = k * sum((row_mean - grand).^2);      % between-subjects
SS_C = n * sum((col_mean - grand).^2);      % between-raters (methods)
SS_T = sum((Y(:) - grand).^2);
SS_E = SS_T - SS_R - SS_C;

df_R = n - 1;
df_C = k - 1;
df_E = (n - 1) * (k - 1);
MS_R = SS_R / df_R;
MS_C = SS_C / df_C;
MS_E = SS_E / df_E;

M.ICC = (MS_R - MS_E) / (MS_R + (k - 1) * MS_E + k * (MS_C - MS_E) / n);

% 95% CI — McGraw & Wong 1996 eqs. with Satterthwaite df
a = (k * M.ICC) / (n * (1 - M.ICC));
b = 1 + (k * M.ICC * (n - 1)) / (n * (1 - M.ICC));
v = (a * MS_C + b * MS_E)^2 / ...
    ((a * MS_C)^2 / (k - 1) + (b * MS_E)^2 / ((n - 1) * (k - 1)));
F_U = finv_local(1 - alpha/2, n - 1, v);
F_L = finv_local(1 - alpha/2, v, n - 1);

M.ICC_lo = n * (MS_R - F_U * MS_E) / ...
           (F_U * (k * MS_C + (k*n - k - n) * MS_E) + n * MS_R);
M.ICC_hi = n * (F_L * MS_R - MS_E) / ...
           (k * MS_C + (k*n - k - n) * MS_E + n * F_L * MS_R);

%% Bland-Altman — differences defined as y - x
d        = y - x;
M.bias    = mean(d);
M.sd_diff = std(d);
tcrit     = tinv(1 - alpha/2, n - 1);

% CI on bias (one-sample t)
se_bias   = M.sd_diff / sqrt(n);
M.bias_lo = M.bias - tcrit * se_bias;
M.bias_hi = M.bias + tcrit * se_bias;
[~, M.bias_p] = ttest(d);

% Limits of agreement and their CIs (Bland 1986)
z95 = 1.959963984540054;                  % norminv(0.975)
M.loa_lo = M.bias - z95 * M.sd_diff;
M.loa_hi = M.bias + z95 * M.sd_diff;
se_loa   = M.sd_diff * sqrt(3 / n);       % Bland 1986 approximation
M.loa_lo_ci = [M.loa_lo - tcrit * se_loa, M.loa_lo + tcrit * se_loa];
M.loa_hi_ci = [M.loa_hi - tcrit * se_loa, M.loa_hi + tcrit * se_loa];

%% Pearson correlation with Fisher-z 95% CI
[M.r, M.r_p] = corr(x, y);
if abs(M.r) < 1
    z  = atanh(M.r);
    se = 1 / sqrt(n - 3);
    M.r_lo = tanh(z - z95 * se);
    M.r_hi = tanh(z + z95 * se);
else
    M.r_lo = M.r;  M.r_hi = M.r;
end

end


function q = finv_local(p, v1, v2)
% Inverse F-CDF by bisection on fcdf.  Written because the Stats Toolbox
% finv on this machine is shadowed by SPM/FieldTrip's Octave-port version
% (which uses lgamma, missing in MATLAB).  fcdf itself is not shadowed.
lo = 1e-6;  hi = 1e6;
for k = 1:80
    mid = 0.5 * (lo + hi);
    if fcdf(mid, v1, v2) < p, lo = mid; else, hi = mid; end
end
q = 0.5 * (lo + hi);
end


function M = fillNaN(M)
flds = {'mean_x','mean_y','sd_x','sd_y','median_x','median_y','iqr_x','iqr_y', ...
        'min_x','max_x','min_y','max_y', ...
        'ICC','ICC_lo','ICC_hi', ...
        'bias','bias_lo','bias_hi','bias_p','sd_diff', ...
        'loa_lo','loa_hi','r','r_lo','r_hi','r_p'};
for i = 1:numel(flds), M.(flds{i}) = NaN; end
M.loa_lo_ci = [NaN NaN];  M.loa_hi_ci = [NaN NaN];
end
