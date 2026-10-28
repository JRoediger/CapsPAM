% supp_postop_ring_vs_segmented_pooled.m
%
% Where does the PRIMARY pooled model (train = 2, (cond|hemID)) gain over the
% simpler ten-segment feature sets?  Postop out-of-fold threshold predictions
% from the ablation capture are split by contact type: ring (contacts 1, 8 of
% the 1-3-3-1 SenSight lead; closest postop analogue of the intraop electrode)
% versus segmented (2-7).  Hemisphere-cluster bootstrap, B = 5000, PERCENTILE
% intervals (descriptive; switch to BCa before quoting in the manuscript).
%
% Complements supp_postop_ring_vs_segmented.m, which instead FITS separate
% postop-only fixed-effects models on each subset and answers a different
% question (and points the other way on the segmented subset; see memory note
% project_ring_vs_segmented).
%
% Result (27 Oct 2026): PAM minus distance, segmented COD +12.9 pp [1.1, 30.2],
% MAE gain 0.084 mA [0.028, 0.145]; ring COD +7.8 [-7.4, 26.6], n.s. Both
% models share the same ring-minus-segmented residual offset (about -0.2 mA),
% so contact-size heterogeneity does not explain the gain. PAM versus field /
% VTA: not significant on either contact type.

repoRoot = fullfile(fileparts(mfilename('fullpath')), '..'); run(fullfile(repoRoot, 'setupPath')); rng(42,'twister'); B = 5000;
P = struct();
for k = 1:6
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_mre_shard%d.mat', k));
    if ~isfile(f), continue; end, S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end
cells = {'seg_PAM','seg_distance','seg_field','seg_vta'};
T = P.seg_PAM_postop.traj; T = T(~isnan(T.obs), :);
key = @(t) strcat(string(t.hemID), '_', string(double(t.Contact)));
k0 = key(T);
pred = nan(height(T), numel(cells));
for c = 1:numel(cells)
    U = P.([cells{c} '_postop']).traj; [tf, loc] = ismember(k0, key(U));
    pred(tf, c) = U.pred(loc(tf));
end
ok = all(~isnan(pred), 2) & ~isnan(T.obs); T = T(ok,:); pred = pred(ok,:);
obs = T.obs; con = double(T.Contact); ring = ismember(con, [1 8]);
hem = categorical(T.hemID); H = categories(hem); nh = numel(H);
fprintf('postop trajectories: %d (ring %d, segmented %d), hemispheres %d\n', numel(obs), sum(ring), sum(~ring), nh);
res = pred - obs;     % positive = model over-predicts threshold
names = {'ring','segmented','all'}; masks = {ring, ~ring, true(size(ring))};
cod = @(p,o) 1 - sum((o-p).^2)/sum((o-mean(o)).^2);
fprintf('\n%-10s %-12s %8s %8s %10s\n', 'subset','model','MAE','COD%','mean res');
for s = 1:3
    m = masks{s};
    for c = 1:numel(cells)
        fprintf('%-10s %-12s %8.3f %8.1f %10.3f\n', names{s}, cells{c}, mean(abs(res(m,c))), 100*cod(pred(m,c), obs(m)), mean(res(m,c)));
    end
end
% bootstrap: MAE(distance) - MAE(PAM) per subset, and mean residual by type
stat = zeros(B, 6);
hidx = arrayfun(@(h) find(hem == H{h}), 1:nh, 'UniformOutput', false);
for b = 1:B
    pick = randi(nh, nh, 1); rows = vertcat(hidx{pick});
    r = res(rows,:); rg = ring(rows);
    stat(b,1) = mean(abs(r(rg,2))) - mean(abs(r(rg,1)));     % ring: dist - PAM
    stat(b,2) = mean(abs(r(~rg,2))) - mean(abs(r(~rg,1)));   % seg:  dist - PAM
    stat(b,3) = mean(r(rg,2)) - mean(r(~rg,2));               % distance: ring minus seg mean residual
    stat(b,4) = mean(r(rg,1)) - mean(r(~rg,1));               % PAM: same
    stat(b,5) = cod(pred(rows(rg),1), obs(rows(rg))) - cod(pred(rows(rg),2), obs(rows(rg)));
    stat(b,6) = cod(pred(rows(~rg),1), obs(rows(~rg))) - cod(pred(rows(~rg),2), obs(rows(~rg)));
end
pt = [mean(abs(res(ring,2)))-mean(abs(res(ring,1))), mean(abs(res(~ring,2)))-mean(abs(res(~ring,1))), ...
      mean(res(ring,2))-mean(res(~ring,2)), mean(res(ring,1))-mean(res(~ring,1)), ...
      100*(cod(pred(ring,1),obs(ring))-cod(pred(ring,2),obs(ring))), 100*(cod(pred(~ring,1),obs(~ring))-cod(pred(~ring,2),obs(~ring)))];
stat(:,5:6) = 100*stat(:,5:6);
lab = {'MAE gain of PAM over distance, ring', 'MAE gain of PAM over distance, segmented', ...
       'distance: mean residual ring minus segmented', 'PAM: mean residual ring minus segmented', ...
       'COD gain of PAM over distance, ring (pp)', 'COD gain of PAM over distance, segmented (pp)'};
fprintf('\n');
for j = 1:6
    q = prctile(stat(:,j), [2.5 97.5]);
    fprintf('%-48s %8.3f  [%8.3f %8.3f]%s\n', lab{j}, pt(j), q(1), q(2), repmat(' *', 1, prod(sign(q)) > 0));
end

% ---- PAM versus field / VTA by contact type -----------------------------------
fprintf('\nPAM minus comparator, COD (pp) and MAE gain, by contact type\n');
for cmp = 3:4
    for s = 1:2
        m = masks{s}; st = zeros(B,2);
        for b = 1:B
            pick = randi(nh, nh, 1); rows = vertcat(hidx{pick}); rr = rows(m(rows));
            st(b,1) = 100*(cod(pred(rr,1),obs(rr)) - cod(pred(rr,cmp),obs(rr)));
            st(b,2) = mean(abs(res(rr,cmp))) - mean(abs(res(rr,1)));
        end
        p1 = 100*(cod(pred(m,1),obs(m)) - cod(pred(m,cmp),obs(m))); p2 = mean(abs(res(m,cmp))) - mean(abs(res(m,1)));
        q1 = prctile(st(:,1),[2.5 97.5]); q2 = prctile(st(:,2),[2.5 97.5]);
        fprintf('  vs %-10s %-10s COD %6.1f [%6.1f %6.1f]%s   MAE %6.3f [%6.3f %6.3f]%s\n', cells{cmp}, names{s}, ...
            p1, q1, repmat(' *',1,prod(sign(q1))>0), p2, q2, repmat(' *',1,prod(sign(q2))>0));
    end
end
