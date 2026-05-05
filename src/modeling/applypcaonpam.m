function [wPAMpca, pcainfo] = applypcaonpam(wPAM, settings, trainind)
% applypcaonpam  Fit PCA on training rows, project all rows onto components.
%
%   The 10 CSTd PAM columns are strongly correlated because adjacent CST
%   segments activate together.  PCA compresses them into ncomp orthogonal
%   components that capture ~90% of the variance while eliminating
%   multicollinearity in the GLME.
%
%   ── Fitting on training rows only ────────────────────────────────────
%   When called inside the LOOCV loop, trainind identifies the training rows.
%   PCA is computed from those rows alone so that the principal axes and mean
%   are not influenced by the held-out (test) patient.  Both training and test
%   rows are then projected onto those training-derived axes — the same
%   transform that would be applied to a truly new patient at inference time.
%
%   When called without trainind (final full-data model after the loop), all
%   rows are used for fitting and a variance-explained summary is printed.
%
%   ── Projection ───────────────────────────────────────────────────────
%   Projection = (wPAM - mu) * coeff
%   where mu is the column mean of the training set (row 1 × 10) and coeff is
%   the 10 × ncomp loading matrix.  bsxfun subtracts mu from every row.
%
%   Inputs
%     wPAM      - (n × nCSTseg) diameter-weighted PAM matrix, values in %
%     settings  - must contain .ncomp (number of retained PCs)
%     trainind  - logical (n×1) index of training rows; omit to use all rows
%
%   Outputs
%     wPAMpca - (n × ncomp) scores in PC space (all rows projected)
%     pcainfo - struct: coeff (10×ncomp), mu (1×10), explained (%), scores

if nargin < 3
    trainind = true(size(wPAM, 1), 1);
end

[coeff, scores, ~, ~, explained, mu] = pca(wPAM(trainind, :), 'NumComponents', settings.ncomp);
pcainfo.explained = explained;
pcainfo.coeff     = coeff;   % saved in trained_model.mat for inference
pcainfo.mu        = mu;      % saved in trained_model.mat for inference
pcainfo.scores    = scores;

if nargin < 3
    fprintf('%d PCA components: %.1f%% variance explained\n', ...
            settings.ncomp, sum(explained(1:settings.ncomp)));
end

% Project all rows (training + test) onto the training-derived PC axes.
wPAMpca = bsxfun(@minus, wPAM, mu) * coeff;
end
