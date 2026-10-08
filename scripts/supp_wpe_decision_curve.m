% supp_wpe_decision_curve.m
%
% WP-E, the optional half of R2-10: "Decision-curve analysis could further
% indicate whether applying the predicted probabilities across clinically
% relevant thresholds is likely to improve decision-making."
%
% WHY THIS IS LABELLED ILLUSTRATIVE. Decision-curve analysis assumes a binary
% treat / do-not-treat decision with a well-defined harm-benefit exchange rate.
% The actual clinical decision here is a RANKING across the contacts of one lead
% -- which contact to programme -- not an independent yes/no per contact. The
% revision strategy reaches the same conclusion and recommends complying anyway,
% on the grounds that one supplementary panel is cheaper than an argument. The
% substantive clinical-utility case is WP-F's.
%
% THE DECISION AS DEFINED HERE. Decision = "avoid this contact". Outcome = a
% motor contraction at a fixed reference amplitude. Net benefit at threshold
% probability pt, per Vickers & Elkin 2006 (Med Decis Making 26:565-574):
%
%     NB(pt) = TP/n - (FP/n) * pt/(1-pt)
%
% where a contact is "avoided" when its predicted probability >= pt. Compared
% against two blanket strategies: avoid none (NB = 0) and avoid all
% (NB = prevalence - (1-prevalence)*pt/(1-pt)).
%
% REFERENCE AMPLITUDE. 3 mA primary, with 2 and 4 mA as sensitivity. Mean
% observed thresholds are 3.3 mA postop and 3.9 mA intraop, so 3 mA sits just
% below the postop mean and well below the intraop mean -- i.e. a setting a
% clinician might plausibly try. The choice is an assumption, not a finding.
%
% UNIT OF ANALYSIS. One row per (trajectory, reference amplitude), i.e. per
% contact -- not per amplitude step. Using all 14 steps per contact would count
% each contact fourteen times and make the prevalence an artefact of the
% amplitude grid.
%
% Usage:  matlab -batch "run('scripts/supp_wpe_decision_curve.m')"
% Saves:  supp_wpe_decision_curve_results.mat

clearvars; close all; clc;
repoRoot = fullfile(fileparts(mfilename('fullpath')), '..');
run(fullfile(repoRoot, 'setupPath'));
rng(42, 'twister');

REF_AMPS = [2 3 4];        % mA; 3 is primary
AMP_GRID = 0.5:0.5:7;      % the 14 amplitude steps per trajectory
PT_GRID  = 0.01:0.01:0.60; % threshold probabilities to sweep
B        = 5000;

%% ---- load the primary model and the amplitude-only baseline ---------------
P = struct();
for k = 1:5
    f = fullfile(repoRoot, sprintf('supp_ablation_preds_shard%d.mat', k));
    if ~isfile(f), continue; end
    S = load(f); fn = fieldnames(S.P);
    for i = 1:numel(fn), P.(fn{i}) = S.P.(fn{i}); end
end

DCA = struct(); rows = {};
for coh = {'postop','intraop'}
    wantCond = 1; if strcmp(coh{1},'intraop'), wantCond = 0; end
    for mdl = {'seg_PAM','M0_amplitude'}
        nm = sprintf('%s_%s', mdl{1}, coh{1});
        if ~isfield(P, nm), continue; end
        F = P.(nm).flat;

        % Rebuild the (trajectory x amplitude) grid. The flat table is stored as
        % 14 consecutive rows per trajectory, in AMP_GRID order -- the same
        % layout loadpamdata produces and getinterpresults relies on.
        n = height(F);
        assert(mod(n, 14) == 0, 'flat table is not a multiple of 14 rows');
        nTraj = n / 14;
        Pm = reshape(F.p,     14, nTraj);
        Ym = reshape(F.y,     14, nTraj);
        Cm = reshape(F.cond,  14, nTraj);
        Hm = reshape(F.hemID, 14, nTraj);

        for ra = REF_AMPS
            ai = find(abs(AMP_GRID - ra) < 1e-9);
            assert(~isempty(ai), 'reference amplitude not on the grid');
            p = Pm(ai,:)'; y = Ym(ai,:)'; cd = Cm(ai,:)'; hm = Hm(ai,:)';
            keep = cd == wantCond & ~isnan(p) & ~isnan(y);
            p = p(keep); y = double(y(keep)); hm = hm(keep);
            if numel(p) < 20, continue; end

            prev = mean(y);
            nb_model = nan(size(PT_GRID));
            nb_all   = nan(size(PT_GRID));
            for t = 1:numel(PT_GRID)
                pt = PT_GRID(t); w = pt/(1-pt);
                av = p >= pt;
                nb_model(t) = sum(y(av))/numel(y) - sum(1-y(av))/numel(y)*w;
                nb_all(t)   = prev - (1-prev)*w;
            end

            % hemisphere cluster bootstrap on the net-benefit curve
            hems = unique(hm); nH = numel(hems);
            rowsH = cell(nH,1);
            for h = 1:nH, rowsH{h} = find(hm == hems(h)); end
            idx = randi(nH, B, nH);
            bsNB = nan(B, numel(PT_GRID));
            for b = 1:B
                rf = vertcat(rowsH{idx(b,:)});
                if numel(rf) < 10, continue; end
                yb = y(rf); pb = p(rf);
                for t = 1:numel(PT_GRID)
                    pt = PT_GRID(t); w = pt/(1-pt);
                    av = pb >= pt;
                    bsNB(b,t) = sum(yb(av))/numel(yb) - sum(1-yb(av))/numel(yb)*w;
                end
            end
            nbLo = prctile(bsNB,  2.5, 1);
            nbHi = prctile(bsNB, 97.5, 1);

            key = sprintf('%s_%s_%dmA', mdl{1}, coh{1}, ra);
            DCA.(key) = struct('pt', PT_GRID, 'nb_model', nb_model, 'nb_all', nb_all, ...
                'nb_lo', nbLo, 'nb_hi', nbHi, 'prev', prev, 'n', numel(y), 'nHem', nH);

            % where does the model curve beat BOTH blanket strategies?
            better = nb_model > max(nb_all, 0) + 1e-12;
            if any(better)
                rng_lo = PT_GRID(find(better,1)); rng_hi = PT_GRID(find(better,1,'last'));
            else
                rng_lo = NaN; rng_hi = NaN;
            end
            fprintf('%-28s n=%3d nHem=%2d prev=%.3f  beats both over pt=[%.2f %.2f]\n', ...
                key, numel(y), nH, prev, rng_lo, rng_hi);
            rows = [rows; {mdl{1}, coh{1}, ra, numel(y), nH, prev, rng_lo, rng_hi, ...
                interp1(PT_GRID, nb_model, 0.10), interp1(PT_GRID, nb_all, 0.10), ...
                interp1(PT_GRID, nb_model, 0.20), interp1(PT_GRID, nb_all, 0.20)}]; %#ok<AGROW>
        end
    end
end

DSUM = cell2table(rows, 'VariableNames', {'model','cohort','refAmp','n','nHem','prev', ...
    'beats_both_lo','beats_both_hi','nb_model_pt10','nb_all_pt10', ...
    'nb_model_pt20','nb_all_pt20'});

fprintf('\n============ net benefit at two illustrative thresholds ============\n');
for i = 1:height(DSUM)
    fprintf('%-14s %-8s %dmA  pt=0.10: model %+.4f vs avoid-all %+.4f   pt=0.20: model %+.4f vs avoid-all %+.4f\n', ...
        DSUM.model{i}, DSUM.cohort{i}, DSUM.refAmp(i), ...
        DSUM.nb_model_pt10(i), DSUM.nb_all_pt10(i), ...
        DSUM.nb_model_pt20(i), DSUM.nb_all_pt20(i));
end

save(fullfile(repoRoot,'supp_wpe_decision_curve_results.mat'), ...
    'DCA','DSUM','PT_GRID','REF_AMPS','B');
fprintf('\n==== saved supp_wpe_decision_curve_results.mat ====\n');
