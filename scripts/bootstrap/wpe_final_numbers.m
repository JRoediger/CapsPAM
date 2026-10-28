% wpe_final_numbers.m
%
% WP-E -- the reported numbers, on the MARGINALISED basis, with intervals.
%
% settings.marginalizeRE integrates the logistic over the fitted random-effects
% covariance instead of evaluating it at zero (see run_looAnalysis.m). That is
% the correct predictive quantity for a held-out patient, so the calibration and
% decision-curve numbers WP-E reports should come from it. This script produces
% them with matching intervals, so point estimates and CIs are on one basis.
%
% Produces, for seg_PAM and M0_amplitude x {postop, intraop}:
%   Brier, Brier skill score vs M0 and vs base rate, calibration slope and
%   intercept, calibration-in-the-large -- each with a hemisphere-level cluster
%   bootstrap BCa interval (B=5000, shared draws so contrasts are paired), and
%   the decision curve at 3 mA.
%
% NOT covered: the 14 other ablation rungs and the WP-D truncation grid still
% have RE = 0 predictions only. Their Brier figures stay on that basis, which is
% internally consistent because every rung there is treated alike.
%
% Usage:  matlab -batch "run('scripts/wpe_final_numbers.m')"
% Saves:  supp_wpe_final_numbers.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
B = 5000;
AMPS = 0.5:0.5:7; REF_AMP = 3; PT_GRID = 0.01:0.01:0.60;

S = load(fullfile(ckDir, 'supp_wpe_marginalize_preds.mat'));

%% ---- assemble cells --------------------------------------------------------
D = struct();
for mdl = {'seg_PAM', 'M0_amplitude'}
    for lab = {'postop', 'intraop'}
        wantCond = 1; if strcmp(lab{1}, 'intraop'), wantCond = 0; end
        for tg = {'re0', 'marg'}
            src = sprintf('%s_%s_%s', mdl{1}, lab{1}, tg{1});
            if ~isfield(S.P, src), continue; end
            F = S.P.(src).flat;
            F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
            key = matlab.lang.makeValidName(src);
            D.(key).F = F; D.(key).isPost = strcmp(lab{1}, 'postop');
        end
    end
end
cells = fieldnames(D);

%% ---- shared draws per cohort ----------------------------------------------
draws = struct();
for ip = [true false]
    k = 'intraop'; if ip, k = 'postop'; end
    sel = cells(cellfun(@(x) D.(x).isPost == ip, cells));
    h = [];
    for i = 1:numel(sel), h = [h; unique(D.(sel{i}).F.hemID)]; end %#ok<AGROW>
    h = unique(h);
    draws.(k).hems = h;
    draws.(k).idx  = randi(numel(h), B, numel(h));
end

%% ---- bootstrap -------------------------------------------------------------
boot = struct();
for c = 1:numel(cells)
    nm = cells{c};
    k = 'intraop'; if D.(nm).isPost, k = 'postop'; end
    hems = draws.(k).hems; idx = draws.(k).idx;
    F = D.(nm).F; nH = numel(hems);
    rws = cell(nH, 1);
    for h = 1:nH, rws{h} = find(F.hemID == hems(h)); end
    pt = local_metrics(double(F.y), F.p);
    bs = nan(B, 4); jk = nan(nH, 4);
    for b = 1:B
        r = vertcat(rws{idx(b,:)});
        if numel(r) < 20 || numel(unique(F.y(r))) < 2, continue; end
        bs(b,:) = local_metrics(double(F.y(r)), F.p(r));
    end
    for h = 1:nH
        r = vertcat(rws{setdiff(1:nH, h)});
        if numel(r) < 20 || numel(unique(F.y(r))) < 2, continue; end
        jk(h,:) = local_metrics(double(F.y(r)), F.p(r));
    end
    boot.(nm).pt = pt; boot.(nm).bs = bs; boot.(nm).jk = jk;
    boot.(nm).rws = {rws}; boot.(nm).idx = idx;
end

names = {'Brier','cal_slope','cal_int','CITL_pp'};
fprintf('\n============ WP-E REPORTED NUMBERS (BCa, B=%d) ============\n', B);
for c = 1:numel(cells)
    nm = cells{c};
    fprintf('\n%s  (n=%d, %d hemispheres)\n', nm, height(D.(nm).F), ...
        numel(unique(D.(nm).F.hemID)));
    for m = 1:4
        [lo, hi] = local_bca(boot.(nm).bs(:,m), boot.(nm).pt(m), boot.(nm).jk(:,m), 0.05);
        sc = 1; if m == 4, sc = 100; end
        fprintf('   %-10s %8.4f  [%8.4f, %8.4f]\n', names{m}, ...
            boot.(nm).pt(m)*sc, lo*sc, hi*sc);
    end
end

%% ---- Brier skill scores, marginalised --------------------------------------
fprintf('\n---- Brier skill score, marginalised basis ----\n');
for lab = {'postop', 'intraop'}
    a = matlab.lang.makeValidName(sprintf('seg_PAM_%s_marg', lab{1}));
    b = matlab.lang.makeValidName(sprintf('M0_amplitude_%s_marg', lab{1}));
    y = double(D.(a).F.y);
    bs_m0   = 1 - boot.(a).pt(1) / boot.(b).pt(1);
    bs_base = 1 - boot.(a).pt(1) / mean((mean(y) - y).^2);
    % paired bootstrap on the skill score against M0
    v = 1 - boot.(a).bs(:,1) ./ boot.(b).bs(:,1);
    j = 1 - boot.(a).jk(:,1) ./ boot.(b).jk(:,1);
    [lo, hi] = local_bca(v, bs_m0, j, 0.05);
    fprintf('  %-8s BSS vs M0 = %.3f [%.3f, %.3f]   BSS vs base rate = %.3f   (base %.1f%%)\n', ...
        lab{1}, bs_m0, lo, hi, bs_base, 100*mean(y));
    % paired dBrier
    dp = boot.(a).pt(1) - boot.(b).pt(1);
    [dlo, dhi] = local_bca(boot.(a).bs(:,1) - boot.(b).bs(:,1), dp, ...
        boot.(a).jk(:,1) - boot.(b).jk(:,1), 0.05);
    fprintf('           dBrier vs M0 = %+.4f [%+.4f, %+.4f]\n', dp, dlo, dhi);
end

%% ---- decision curve on the marginalised predictions ------------------------
fprintf('\n---- decision curve at %g mA, marginalised ----\n', REF_AMP);
DCA = struct();
ai = find(abs(AMPS - REF_AMP) < 1e-9);
for mdl = {'seg_PAM', 'M0_amplitude'}
    for lab = {'postop', 'intraop'}
        wantCond = 1; if strcmp(lab{1}, 'intraop'), wantCond = 0; end
        src = sprintf('%s_%s_marg', mdl{1}, lab{1});
        if ~isfield(S.P, src), continue; end
        F = S.P.(src).flat;
        n = height(F); assert(mod(n, 14) == 0);
        Pm = reshape(F.p, 14, []); Ym = reshape(F.y, 14, []);
        Cm = reshape(F.cond, 14, []); Hm = reshape(F.hemID, 14, []);
        p = Pm(ai,:)'; y = Ym(ai,:)'; cd = Cm(ai,:)'; hm = Hm(ai,:)';
        keep = cd == wantCond & ~isnan(p) & ~isnan(y);
        p = p(keep); y = double(y(keep)); hm = hm(keep);
        prev = mean(y);
        nbM = nan(size(PT_GRID)); nbA = nan(size(PT_GRID));
        for t = 1:numel(PT_GRID)
            w = PT_GRID(t)/(1-PT_GRID(t)); av = p >= PT_GRID(t);
            nbM(t) = sum(y(av))/numel(y) - sum(1-y(av))/numel(y)*w;
            nbA(t) = prev - (1-prev)*w;
        end
        better = nbM > max(nbA, 0) + 1e-12;
        if any(better)
            r1 = PT_GRID(find(better,1)); r2 = PT_GRID(find(better,1,'last'));
        else
            r1 = NaN; r2 = NaN;
        end
        key = matlab.lang.makeValidName(sprintf('%s_%s', mdl{1}, lab{1}));
        DCA.(key) = struct('pt', PT_GRID, 'nb_model', nbM, 'nb_all', nbA, ...
            'prev', prev, 'n', numel(y), 'nHem', numel(unique(hm)), ...
            'beats_lo', r1, 'beats_hi', r2);
        fprintf('  %-22s n=%3d prev=%.3f  beats both over pt=[%.2f %.2f]\n', ...
            key, numel(y), prev, r1, r2);
    end
end

save(fullfile(ckDir, 'supp_wpe_final_numbers.mat'), 'boot', 'DCA', 'B', 'names');
fprintf('\n==== saved supp_wpe_final_numbers.mat ====\n');

%% ---- local functions -------------------------------------------------------
function v = local_metrics(y, p)
eps0 = 1e-10;   % converged bound: slope stable for eps <= 1e-8, 1e-6 still moved intraop (0.967 vs 0.961)
pc = min(max(p, eps0), 1 - eps0);
lp = log(pc ./ (1 - pc));
v = nan(1, 4);
v(1) = mean((p - y).^2);
v(4) = mean(p) - mean(y);
X = [ones(numel(lp),1), lp]; b = [0; 1];
dev = local_dev(X, b, y);
for it = 1:100
    eta = max(min(X*b, 30), -30);
    mu = 1 ./ (1 + exp(-eta));
    W = max(mu .* (1 - mu), 1e-9);
    H = X' * (X .* W);
    if rcond(H) < 1e-12, break; end
    st = H \ (X' * (y - mu));
    if any(~isfinite(st)), break; end
    t = 1; ok = false;
    for ls = 1:12
        bn = b + t*st; dn = local_dev(X, bn, y);
        if isfinite(dn) && dn <= dev + 1e-12, ok = true; break; end
        t = t/2;
    end
    if ~ok, break; end
    rel = abs(dev - dn) / (abs(dn) + 0.1);
    b = bn; dev = dn;
    if rel < 1e-8, break; end
end
if all(isfinite(b)), v(2) = b(2); v(3) = b(1); end
end

function d = local_dev(X, b, y)
eta = max(min(X*b, 30), -30);
mu = min(max(1 ./ (1 + exp(-eta)), 1e-12), 1 - 1e-12);
d = -2 * sum(y .* log(mu) + (1 - y) .* log(1 - mu));
end

function [lo, hi] = local_bca(v, theta, jkv, alpha)
v = v(~isnan(v)); jkv = jkv(~isnan(jkv));
if isempty(v) || numel(jkv) < 3, lo = NaN; hi = NaN; return; end
z0 = norminv(max(min(mean(v < theta), 1-1e-6), 1e-6));
jb = mean(jkv);
num = sum((jb - jkv).^3); den = 6*(sum((jb - jkv).^2))^1.5;
acc = 0; if den > 0, acc = num/den; end
zl = norminv(alpha/2); zu = norminv(1-alpha/2);
a1 = normcdf(z0 + (z0+zl)/(1-acc*(z0+zl)));
a2 = normcdf(z0 + (z0+zu)/(1-acc*(z0+zu)));
a1 = max(min(a1, 1-1e-6), 1e-6); a2 = max(min(a2, 1-1e-6), 1e-6);
lo = prctile(v, 100*min(a1,a2)); hi = prctile(v, 100*max(a1,a2));
end
