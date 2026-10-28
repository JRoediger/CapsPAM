% wpe_brier_forest.m
%
% WP-E -> WP-A. Paired Brier contrasts in the SAME contrast structure as the
% existing ablation forest plots (COD, AUC, MAE, ranking), so a Brier panel can
% sit beside them.
%
% ORIENTATION. Brier is an error score, so a raw dBrier is negative when the
% richer model wins -- the opposite of every other panel. This script therefore
% reports the paired difference in BRIER SKILL SCORE against each cohort's own
% base rate:
%
%     BSS = 1 - Brier / Brier_baserate ,   Brier_baserate = mean((mean(y)-y).^2)
%     dBSS(A,B) = BSS_A - BSS_B = (Brier_B - Brier_A) / Brier_baserate
%
% which is a monotone rescaling of -dBrier, is dimensionless like COD, and is
% positive when A is the better model -- matching dCOD and dAUC. The base rate
% is recomputed inside every bootstrap draw, so the normalisation is resampled
% rather than held fixed. Raw dBrier is printed alongside for the record.
%
% BASIS. Reads supp_ablation_preds_shard*.mat, the capture WP-A's other four
% panels come from, so all five panels are mutually consistent. Those
% predictions predate settings.marginalizeRE (now default true). Re-running the
% capture would leave COD, MAE and ranking bit-identical and move AUC in the 4th
% decimal, but would change Brier -- so if the capture is regenerated, all five
% panels must be regenerated together.
%
% Usage:  matlab -batch "run('scripts/wpe_brier_forest.m')"
% Saves:  supp_wpe_brier_forest.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..', '..');
run(fullfile(repoRoot, 'setupPath'));
ckDir = fullfile(repoRoot, 'results', 'checkpoints');   % intermediate .mat checkpoints (gitignored; see docs/REPRODUCING.md)
rng(42, 'twister');
B = 5000;

%% ---- load the ablation capture --------------------------------------------
P = struct();
for k = 1:5
    f = fullfile(ckDir, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
cells = fieldnames(P);

D = struct();
for c = 1:numel(cells)
    nm = cells{c};
    isPost = contains(nm, 'postop');
    wantCond = 0; if isPost, wantCond = 1; end
    F = P.(nm).flat;
    F = F(F.cond == wantCond & ~isnan(F.y) & ~isnan(F.p), :);
    D.(nm).F = F; D.(nm).isPost = isPost;
end

%% ---- shared draws per cohort (paired contrasts) ---------------------------
draws = struct();
for ip = [true false]
    key = 'intraop'; if ip, key = 'postop'; end
    sel = cells(cellfun(@(x) D.(x).isPost == ip, cells));
    h = [];
    for i = 1:numel(sel), h = [h; unique(D.(sel{i}).F.hemID)]; end %#ok<AGROW>
    h = unique(h);
    draws.(key).hems = h;
    draws.(key).idx  = randi(numel(h), B, numel(h));
    fprintf('%s: %d hemisphere clusters\n', key, numel(h));
end

%% ---- bootstrap Brier and BSS per cell -------------------------------------
boot = struct();
for c = 1:numel(cells)
    nm = cells{c};
    key = 'intraop'; if D.(nm).isPost, key = 'postop'; end
    hems = draws.(key).hems; idx = draws.(key).idx;
    F = D.(nm).F; nH = numel(hems);
    rws = cell(nH, 1);
    for h = 1:nH, rws{h} = find(F.hemID == hems(h)); end
    pt = local_bs(double(F.y), F.p);
    bs = nan(B, 2); jk = nan(nH, 2);
    for b = 1:B
        r = vertcat(rws{idx(b,:)});
        if numel(r) < 20 || numel(unique(F.y(r))) < 2, continue; end
        bs(b,:) = local_bs(double(F.y(r)), F.p(r));
    end
    for h = 1:nH
        r = vertcat(rws{setdiff(1:nH, h)});
        if numel(r) < 20 || numel(unique(F.y(r))) < 2, continue; end
        jk(h,:) = local_bs(double(F.y(r)), F.p(r));
    end
    boot.(nm).pt = pt; boot.(nm).bs = bs; boot.(nm).jk = jk;
end

%% ---- the contrast structure of the existing forest plots ------------------
% Group labels and row labels copied from the AUC panel so the Brier panel
% lines up row for row.
fams = {'distance', 'Distance'; 'vta', 'VTA @200 V/m'; 'field', 'Mean field'; 'PAM', 'PAM'};
spec = {};   % {group, label, A, B, cohort, slug}
for coh = {'postop', 'intraop'}
    for f = 1:size(fams, 1)
        spec = [spec; {sprintf('Gradient — %s', coh{1}), fams{f,2}, ...
            sprintf('seg_%s', fams{f,1}), sprintf('one_%s', fams{f,1}), coh{1}, ...
            sprintf('gb-%s-%s', coh{1}(1:5), fams{f,1})}]; %#ok<AGROW>
    end
end
basePost = {'angle', 'vs Angle'; 'distance', 'vs Distance'; 'vta', 'vs VTA @200 V/m'; 'field', 'vs Mean field'};
baseIntra = {'distance', 'vs Distance'; 'vta', 'vs VTA @200 V/m'; 'field', 'vs Mean field'};
for f = 1:size(basePost, 1)
    spec = [spec; {'PAM minus baseline — postop', basePost{f,2}, 'seg_PAM', ...
        sprintf('seg_%s', basePost{f,1}), 'postop', sprintf('ib-post-%s', basePost{f,1})}]; %#ok<AGROW>
end
for f = 1:size(baseIntra, 1)
    spec = [spec; {'PAM minus baseline — intraop', baseIntra{f,2}, 'seg_PAM', ...
        sprintf('seg_%s', baseIntra{f,1}), 'intraop', sprintf('ib-intra-%s', baseIntra{f,1})}]; %#ok<AGROW>
end

%% ---- paired contrasts ------------------------------------------------------
fprintf('\n%-30s %-18s %10s %10s %10s %6s   %10s\n', 'group', 'row', ...
    'dBSS', 'lo', 'hi', 'sig', 'dBrier');
rows = {}; js = '';
for i = 1:size(spec, 1)
    a = matlab.lang.makeValidName(sprintf('%s_%s', spec{i,3}, spec{i,5}));
    b = matlab.lang.makeValidName(sprintf('%s_%s', spec{i,4}, spec{i,5}));
    if ~isfield(boot, a) || ~isfield(boot, b)
        fprintf('  missing %s or %s\n', a, b); continue;
    end
    % metric 2 = BSS (higher better), metric 1 = Brier (lower better)
    dpt = boot.(a).pt(2) - boot.(b).pt(2);
    dbs = boot.(a).bs(:,2) - boot.(b).bs(:,2);
    djk = boot.(a).jk(:,2) - boot.(b).jk(:,2);
    [lo, hi] = local_bca(dbs, dpt, djk, 0.05);
    dBrier = boot.(a).pt(1) - boot.(b).pt(1);
    sig = double((lo * hi) > 0);
    fprintf('%-30s %-18s %10.4f %10.4f %10.4f %6d   %10.4f\n', ...
        spec{i,1}, spec{i,2}, dpt, lo, hi, sig, dBrier);
    rows = [rows; {spec{i,6}, spec{i,1}, spec{i,2}, dpt, lo, hi, sig, dBrier}]; %#ok<AGROW>
    js = [js sprintf('{slug:''%s'', group:''%s'', label:''%s'', delta:%.4f, lo:%.4f, hi:%.4f, sig:%d},', ...
        spec{i,6}, spec{i,1}, spec{i,2}, dpt, lo, hi, sig)]; %#ok<AGROW>
end

FOREST = cell2table(rows, 'VariableNames', ...
    {'slug','group','label','dBSS','lo','hi','sig','dBrier'});
save(fullfile(ckDir, 'supp_wpe_brier_forest.mat'), 'FOREST', 'boot', 'B');
fprintf('\n---- widget rows ----\n%s\n', js);
fprintf('\n==== saved supp_wpe_brier_forest.mat ====\n');

%% ---- local functions -------------------------------------------------------
function v = local_bs(y, p)
% [Brier, Brier skill score vs this sample's own base rate]
br   = mean((p - y).^2);
bref = mean((mean(y) - y).^2);
v = [br, 1 - br/bref];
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
