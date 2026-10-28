function res = topBottomAccuracy_new(overview, condMode, n, nBoot, alpha)
% topBottomAccuracy_new  Contact-level top/bottom accuracy with bootstrap CIs.
%
%   Runs 8 standard configurations (top/bottom × 4 contact groupings),
%   computes bootstrap confidence intervals, plots accuracy vs chance, and
%   returns a results table.
%
%   Usage:
%     res = topBottomAccuracy_new(overview, '1', 1);
%     res = topBottomAccuracy_new(overview, '1', 1, 5000, 0.05);
%
%   condMode  '0'=intraop, '1'=postop, 'both'
%   n         rank cutoff (1 = top-1 / bottom-1)
%   nBoot     bootstrap iterations (default 5000)
%   alpha     CI level (default 0.05 → 95% CI; was 0.10 before 16 Oct 2026)

    if nargin < 2 || isempty(condMode), condMode = '1';   end
    if nargin < 3 || isempty(n),        n = 1;            end
    if nargin < 4 || isempty(nBoot),    nBoot = 5000;     end
    if nargin < 5 || isempty(alpha),    alpha = 0.05;     end

    modes       = ["top","bottom","top","bottom","top","bottom","top","bottom"];
    contactMode = ["all","all","level","level","dir","dir","dir_level","dir_level"];
    labels      = contactMode + "_" + modes;

    acc    = nan(8, 1);
    chance = nan(8, 1);
    pval   = nan(8, 1);
    acc_lo = nan(8, 1);  acc_hi = nan(8, 1);
    ch_lo  = nan(8, 1);  ch_hi  = nan(8, 1);
    nUse   = nan(8, 1);
    Tobs   = nan(8, 1);

    for i = 1:8
        [acc(i), chance(i), pval(i), stats, ci, meta] = topBottomAccuracy_core( ...
            overview, char(modes(i)), condMode, n, char(contactMode(i)), nBoot, alpha);

        acc_lo(i) = ci.acc(1);    acc_hi(i) = ci.acc(2);
        ch_lo(i)  = ci.chance(1); ch_hi(i)  = ci.chance(2);
        nUse(i)   = meta.nUse;
        Tobs(i)   = meta.T_obs;
    end

    res = table(modes', contactMode', repmat(n, 8, 1), acc, chance, pval, ...
        acc_lo, acc_hi, ch_lo, ch_hi, nUse, Tobs, ...
        'VariableNames', {'mode','contactMode','n','acc_pct','chance_pct','pval', ...
                          'acc_ci_lo','acc_ci_hi','chance_ci_lo','chance_ci_hi','nUse','T_obs'});
    res.delta_pct = res.acc_pct - res.chance_pct;

    % Bar chart: accuracy vs chance with bootstrap CI error bars
    X = 1:8;
    Y = [acc chance];
    figure;
    bar(X, Y);
    xticks(X);
    xticklabels(labels);
    xtickangle(45);
    ylabel('%');
    legend({'Accuracy','Chance'}, 'Location', 'northwest');
    title(sprintf('Top/Bottom-%d (%s): Accuracy vs Chance (+%.0f%% bootstrap CI, B=%d)', ...
        n, condMode, 100 * (1 - alpha), nBoot));
    hold on
    dx = 0.15;
    errorbar(X - dx, acc,    acc - acc_lo,    acc_hi - acc,    'LineStyle', 'none');
    errorbar(X + dx, chance, chance - ch_lo,  ch_hi - chance,  'LineStyle', 'none');
    hold off

    disp(res(:, {'contactMode','mode','acc_pct','chance_pct','pval', ...
                 'acc_ci_lo','acc_ci_hi','chance_ci_lo','chance_ci_hi','T_obs','nUse'}));
end


function [acc, chanceLevel, pval, stats, ci, meta] = topBottomAccuracy_core( ...
        overview, mode, condMode, n, contactMode, nBoot, alpha)
% Core implementation: computes accuracy, Poisson-binomial p-value,
% and bootstrap CIs for one (mode × contactMode) configuration.

    arguments
        overview    table
        mode        (1,:) char {mustBeMember(mode, {'top','bottom'})}
        condMode    (1,:) char {mustBeMember(condMode, {'0','1','both'})}
        n           (1,1) double {mustBeInteger, mustBePositive}
        contactMode (1,:) char {mustBeMember(contactMode, {'all','dir','dir_level','level'})}
        nBoot       (1,1) double {mustBeInteger, mustBePositive} = 5000
        alpha       (1,1) double {mustBeGreaterThan(alpha,0), mustBeLessThan(alpha,1)} = 0.05
    end

    if ~ismember('Contact', overview.Properties.VariableNames)
        error('topBottomAccuracy_core: overview must contain a ''Contact'' column.');
    end

    % Normalise Contact to numeric 1..8
    if iscategorical(overview.Contact)
        contactNum = str2double(string(overview.Contact));
    else
        contactNum = overview.Contact;
    end
    overview.Contact = contactNum;

    % Filter by condition
    switch condMode
        case '0',    overview = overview(overview.cond == 0, :);
        case '1',    overview = overview(overview.cond == 1, :);
        case 'both'  % no filter
    end

    if any(isnan(overview.Contact))
        error('topBottomAccuracy_core: Contact could not be converted to numeric 1..8.');
    end

    % Remove rows without valid clinical threshold
    overview = overview(~isnan(overview.ClinAny), :);
    if height(overview) == 0
        error('topBottomAccuracy_core: no data with valid ClinAny for condMode = %s.', condMode);
    end

    % Derive electrode level: 1:[1], 2:[2 3 4], 3:[5 6 7], 4:[8]
    contact = overview.Contact;
    level   = zeros(size(contact));
    level(contact == 1)           = 1;
    level(ismember(contact, 2:4)) = 2;
    level(ismember(contact, 5:7)) = 3;
    level(contact == 8)           = 4;
    overview.Level = level;

    % Contact filter / aggregation
    switch contactMode
        case 'all'
            % no filter
        case 'dir'
            overview = overview(ismember(overview.Contact, 2:7), :);
        case 'dir_level'
            overview = overview(ismember(overview.Contact, 2:7), :);
        case 'level'
            G        = findgroups(overview.hemID, overview.Level);
            hemID_u  = splitapply(@(x) x(1),  overview.hemID,  G);
            level_u  = splitapply(@(x) x(1),  overview.Level,  G);
            clin_m   = splitapply(@mean,       overview.ClinAny, G);
            yhat_m   = splitapply(@mean,       overview.yhat,   G);
            overviewNew = table(hemID_u, level_u, clin_m, yhat_m, ...
                'VariableNames', {'hemID','Level','ClinAny','yhat'});
            if ismember('cond', overview.Properties.VariableNames)
                overviewNew.cond = splitapply(@mean, overview.cond, G);
            end
            overview = overviewNew;
    end

    if height(overview) == 0
        error('topBottomAccuracy_core: no data after applying contactMode = %s.', contactMode);
    end

    % Define groups
    switch contactMode
        case {'all','dir','level'}
            grp = findgroups(overview.hemID);
        case 'dir_level'
            grp = findgroups(overview.hemID, overview.Level);
    end
    nGroups     = max(grp);
    hemID_group = splitapply(@(x) x(1), overview.hemID, grp);
    K_group     = splitapply(@numel,    overview.ClinAny, grp);
    if strcmp(contactMode, 'dir_level')
        Level_group = splitapply(@(x) x(1), overview.Level, grp);
    else
        Level_group = nan(nGroups, 1);
    end

    correct        = false(nGroups, 1);
    chancePerGroup = nan(nGroups, 1);
    M_group        = nan(nGroups, 1);

    for i = 1:nGroups
        rows = (grp == i);
        clin = overview.ClinAny(rows);
        pred = overview.yhat(rows);
        K    = K_group(i);
        if K == 0, continue; end

        switch mode
            case 'top'
                extremeClin = max(clin);
                idxClin     = (clin == extremeClin);
                [~, sortIdxPred] = sort(pred, 'descend');
            case 'bottom'
                extremeClin = min(clin);
                idxClin     = (clin == extremeClin);
                [~, sortIdxPred] = sort(pred, 'ascend');
        end

        k = min(n, K);
        idxPredTopN = false(size(pred));
        idxPredTopN(sortIdxPred(1:k)) = true;
        correct(i) = any(idxClin & idxPredTopN);

        M = sum(idxClin);
        M_group(i) = M;
        if M == 0
            chancePerGroup(i) = NaN;
        elseif (K - M) < k
            chancePerGroup(i) = 1;
        else
            chancePerGroup(i) = 1 - nchoosek(K - M, k) / nchoosek(K, k);
        end
    end

    % Remove groups without valid chance level
    validMask     = ~isnan(chancePerGroup);
    correct_valid = correct(validMask);
    chance_valid  = chancePerGroup(validMask);
    hemID_valid   = hemID_group(validMask);
    Level_valid   = Level_group(validMask);
    K_valid       = K_group(validMask);
    M_valid       = M_group(validMask);

    nUse = numel(chance_valid);
    if nUse == 0
        error('topBottomAccuracy_core: no groups with valid chance level.');
    end

    acc         = 100 * mean(correct_valid);
    chanceLevel = 100 * mean(chance_valid);

    % Poisson-binomial p-value (exact)
    T_obs = sum(correct_valid);
    p_vec = chance_valid(:)';
    pmf   = 1;
    for j = 1:numel(p_vec)
        pmf = conv(pmf, [1 - p_vec(j), p_vec(j)]);
    end
    pval = max(min(sum(pmf(T_obs + 1:end)), 1), 0);

    stats = table(hemID_valid, Level_valid, K_valid, M_valid, logical(correct_valid), chance_valid, ...
        'VariableNames', {'hemID','Level','K','M','correct','chance'});

    % Bootstrap CIs by resampling HEMISPHERES (leads), not groups.  For the
    % 'all', 'dir' and 'level' schemes a group is a hemisphere, so this is
    % identical to resampling groups.  For 'dir_level' a hemisphere holds two
    % triplets (levels 1 and 2), which are not independent; both are drawn
    % together, consistent with the hemisphere-level bootstrap used for all
    % other performance metrics (Methods 4.8).  (Changed 16 Oct 2026, R1-7.)
    [~, ~, clusterOf] = unique(hemID_valid);   % cluster index per valid group
    nClust = max(clusterOf);
    members = accumarray(clusterOf, (1:nUse)', [nClust 1], @(v) {v});
    idx    = randi(nClust, nClust, nBoot);
    acc_bs = nan(1, nBoot); ch_bs = nan(1, nBoot);
    for b = 1:nBoot
        sel = vertcat(members{idx(:, b)});
        acc_bs(b) = mean(correct_valid(sel));
        ch_bs(b)  = mean(chance_valid(sel));
    end
    lo = alpha / 2;
    hi = 1 - alpha / 2;
    ci.acc    = 100 * [quantile(acc_bs, lo), quantile(acc_bs, hi)];
    ci.chance = 100 * [quantile(ch_bs,  lo), quantile(ch_bs,  hi)];

    meta.nUse  = nUse;
    meta.T_obs = T_obs;
end
