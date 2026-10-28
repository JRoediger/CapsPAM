function settings = definemdlfm(settings)
% definemdlfm  Build the GLME formula string from settings.mdl.predictor.
%
%   ── Condition interaction ─────────────────────────────────────────────
%   When both intraop (cond=0) and postop (cond=1) recordings are included
%   in training (train==2), intraop and postop share fundamentally different
%   dose-response relationships.  A cond* interaction prefix is therefore
%   added to every predictor so the model estimates separate slopes for each
%   condition.  This avoids the model averaging across the two groups, which
%   would degrade predictions for both.
%
%   ── PCA substitution ──────────────────────────────────────────────────
%   The 10 CSTd PAM features are strongly collinear (adjacent CST segments
%   activate together).  With applypca=true the raw CSTd columns are replaced
%   by the first ncomp orthogonal principal components (PCAtract_1 … ncomp),
%   which were selected by scree plot to capture ~90% of PAM variance while
%   eliminating multicollinearity.
%
%   ── Resulting formula (paper configuration) ──────────────────────────
%   With train=2, applypca=true, ncomp=4, Amplitude + 10 CSTd predictors:
%
%     ClinAny ~ cond*Amplitude + cond*PCAtract_1 + cond*PCAtract_2 +
%               cond*PCAtract_3 + cond*PCAtract_4
%
%   ── Random effects (sensitivity analysis) ───────────────────────────────
%   settings.randomEffects selects an optional random-effects term appended
%   to the fixed-effect formula built below. Random effects are NOT part of
%   fitglme's default behaviour — they must be explicit in the formula
%   string, so this field is the only thing that adds one. Values:
%     'none'       — fixed-effects-only formula, exactly the ORIGINALLY
%                   PUBLISHED primary model. No term appended. This was the
%                   default before the revision; it is now opt-in.
%     '1|hemID'    — a single random intercept per patient x hemisphere,
%                   shared across intraop and postop measurements of the
%                   same electrode. Tested as a sensitivity analysis;
%                   found to be statistically real in-sample but to
%                   mis-specify the postop cohort under pooled training
%                   (forces one shared deviation across two different
%                   measurement conditions for the same location).
%     'cond|hemID' — (DEFAULT since the revision) a condition-specific
%                   (correlated intercept + slope) random effect per
%                   electrode. Because cond is binary this is simply two
%                   condition-specific random intercepts per electrode with
%                   an unstructured correlation between them; '1|hemID' is
%                   the special case that constrains those two to be equal
%                   (correlation fixed at 1, equal variances). cond varies
%                   WITHIN electrode, so the design calls for its random
%                   slope (Barr et al. 2013). Resolves the
%                   (1|hemID) mis-specification above; matches or exceeds
%                   every more complex alternative tested (including
%                   (1|Code)+(cond|hemID) and postop row-reweighting) in
%                   full cross-validation. See
%                   the revision analysis notes (WP-B/WP-D summary, not part of the repository)
%                   for the complete comparison.
%   run_looAnalysis.m uses settings.hasRandomEffects (set below) to decide
%   whether fitglme needs FitMethod='Laplace' (required for a valid
%   likelihood when random effects are present) and whether predict() needs
%   'Conditional', false (required because a held-out LOOCV patient's
%   hemID/Code groups are, by construction, never in the training data).
%
%   ── Marginalising the random effect at prediction time ─────────────────
%   settings.marginalizeRE (DEFAULT TRUE; no effect without random effects)
%     true  — (default) integrate the logistic over the fitted random-effects
%             distribution by Gauss-Hermite quadrature, giving the
%             population-average probability. This is the correct predictive
%             quantity for a held-out patient, whose electrode-specific
%             deviation is unknowable by construction.
%     false — predict() at 'Conditional', false, i.e. the random-effects
%             vector evaluated at ZERO: the probability for an AVERAGE
%             ELECTRODE, which under a non-linear link is a different
%             quantity from the average probability across electrodes. It
%             yields probabilities pushed away from 0.5 and depresses the
%             calibration slope below 1 even for a correctly specified model
%             (0.57 vs 0.91 postop; WP-E, scripts/supp_wpe_calibration.m).
%             Retained only to reproduce captures made before 8 Oct 2026.
%
%   This defaults to TRUE, unlike truncate, because it is
%   not an analysis choice: there is no setting in which the zero-random-
%   effect prediction is the right one for a held-out patient. Leaving it
%   opt-in would make the wrong prediction the silent default.
%   Threshold predictions are EXACTLY unchanged, and with them COD, MAE and
%   contact-ranking accuracy: thresholds are read at exactly p = 0.5, a fixed
%   point of the transform, and getinterpresults recomputes that crossing
%   from the fixed-effect coefficients regardless. Verified at 0.000e+00 by
%   scripts/wpe_marginalize_capture.m.
%
%   Pooled AUC is NOT exactly unchanged. The transform is strictly increasing
%   in the linear predictor and so preserves ordering within a fold, but each
%   LOOCV fold fits its own covariance and therefore applies a slightly
%   different transform, so pooling folds can reorder rows across them.
%   Observed: 4.8e-4 (PAM postop), 2.6e-4 (PAM intraop), 4.6e-4 (M0 intraop),
%   6.8e-3 (M0 postop, which has few distinct predicted values so ties
%   dominate). Row-level probabilities, and therefore Brier and calibration,
%   are what this setting is for.
%
%   settings.fm (output) is passed verbatim to fitglme in run_looAnalysis.

if ~isfield(settings, 'randomEffects') || isempty(settings.randomEffects)
    settings.randomEffects = 'cond|hemID';
end
% Accepts either a single term ('cond|hemID') or a cell array of terms
% ({'1|Code', 'cond|hemID'}), each wrapped in its own parentheses when the
% formula is assembled. The cell form is what adds a patient-level intercept
% on top of the electrode-level structure.
if ischar(settings.randomEffects) || isstring(settings.randomEffects)
    reTerms = {char(settings.randomEffects)};
else
    reTerms = cellfun(@char, settings.randomEffects, 'UniformOutput', false);
end
settings.hasRandomEffects = ~(numel(reTerms) == 1 && strcmp(reTerms{1}, 'none'));

if ~isfield(settings, 'marginalizeRE') || isempty(settings.marginalizeRE)
    settings.marginalizeRE = true;
end

settings.npred = length(settings.mdl.predictor);

% train==2 means cond~=2 — always true — so all rows enter training.
% In this case the two conditions must be distinguished via an interaction.
addcond = '';
if settings.train == 2
    settings.mdl.cond_fixedeff = true;
    addcond = 'cond*';   % MATLAB shorthand: cond*X expands to cond + X + cond:X
else
    settings.mdl.cond_fixedeff = false;
end

% Build predictor string from raw columns (replaced below if PCA is active).
predictor_string = [addcond, settings.mdl.predictor{1}];
for i = 2:settings.npred
    predictor_string = strcat(predictor_string, '+', addcond, settings.mdl.predictor{i});
end

% With applypca=true, replace the 10 raw CSTd terms with ncomp PC terms.
% Amplitude is kept as a separate predictor because it is not a PAM feature
% and should not be included in the PAM PCA.
if settings.applypca && settings.npred > 1
    predictor_string = '';
    for i = 1:settings.ncomp
        predictor_string = [predictor_string, addcond, 'PCAtract_', num2str(i), ' + '];
    end
    predictor_string = predictor_string(1:end-3);   % strip trailing ' + '
    if any(strcmp(settings.mdl.predictor, 'Amplitude'))
        predictor_string = [addcond, 'Amplitude + ', predictor_string];
    end
end

settings.fm = ['ClinAny ~ ', predictor_string];
if settings.hasRandomEffects
    % With train ~= 2 only ONE condition is present, so a cond-varying random
    % term is unidentifiable: cond is constant within every cluster, leaving
    % the slope with no within-cluster contrast to estimate. Degrade it to a
    % plain intercept, mirroring what is done above for the cond* fixed
    % effects. Without this guard a single-cohort run with the default
    % 'cond|hemID' fits a singular random-effects covariance.
    usedTerms = reTerms;
    if ~settings.mdl.cond_fixedeff
        for t = 1:numel(usedTerms)
            if contains(usedTerms{t}, 'cond')
                usedTerms{t} = regexprep(usedTerms{t}, '^\s*cond\s*\|', '1|');
            end
        end
        % Degrading can collide two terms onto the same grouping factor.
        usedTerms = unique(usedTerms, 'stable');
    end
    settings.randomEffectsUsed = strjoin(usedTerms, ') + (');
    settings.fm = [settings.fm, ' + (', settings.randomEffectsUsed, ')'];
else
    settings.randomEffectsUsed = 'none';
end
end
