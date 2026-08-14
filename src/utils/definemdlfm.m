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
%     'none'       (default) — fixed-effects-only formula, exactly the
%                   paper's primary model. No term appended.
%     '1|hemID'    — a single random intercept per patient x hemisphere,
%                   shared across intraop and postop measurements of the
%                   same electrode. Tested as a sensitivity analysis;
%                   found to be statistically real in-sample but to
%                   mis-specify the postop cohort under pooled training
%                   (forces one shared deviation across two different
%                   measurement conditions for the same location).
%     'cond|hemID' — a condition-specific (correlated intercept + slope)
%                   random effect per electrode: RECOMMENDED. Resolves the
%                   (1|hemID) mis-specification above; matches or exceeds
%                   every more complex alternative tested (including
%                   (1|Code)+(cond|hemID) and postop row-reweighting) in
%                   full cross-validation. See
%                   Review/WP-B_WP-D_Analysis/WPB_WPD_Analysis_Summary.md
%                   for the complete comparison.
%   run_looAnalysis.m uses settings.hasRandomEffects (set below) to decide
%   whether fitglme needs FitMethod='Laplace' (required for a valid
%   likelihood when random effects are present) and whether predict() needs
%   'Conditional', false (required because a held-out LOOCV patient's
%   hemID/Code groups are, by construction, never in the training data).
%
%   settings.fm (output) is passed verbatim to fitglme in run_looAnalysis.

if ~isfield(settings, 'randomEffects') || isempty(settings.randomEffects)
    settings.randomEffects = 'none';
end
settings.hasRandomEffects = ~strcmp(settings.randomEffects, 'none');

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
    settings.fm = [settings.fm, ' + (', settings.randomEffects, ')'];
end
end
