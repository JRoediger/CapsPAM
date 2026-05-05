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
%   The random-effects term (1|hemID) is appended by fitglme when the table
%   column hemID exists; it is not part of the formula string built here.
%
%   settings.fm (output) is passed verbatim to fitglme in run_looAnalysis.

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
end
