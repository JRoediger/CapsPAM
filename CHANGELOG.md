# Changelog

## 1.1.1 (2026-12-08) — publication release

Release accompanying the published article (npj Digital Medicine, 2026,
https://doi.org/10.1038/s41746-026-03640-z). No changes to analyses, models or results.

- Interactive figure scripts (`scripts/figures/_interactive/`): a pseudonymous
  subject code replaced by the placeholder `<SUBJECT>`, completing the change
  of 1.1.0 (the code has also been removed from the repository history).
- Citation metadata: article DOI, publication status, author order as in the
  published article.

## 1.1.0 (2026-10-29) — manuscript revision

Analysis additions for the revised manuscript (npj Digital Medicine, major revision):

- Primary model refitted as a generalized linear mixed-effects model with a
  condition-specific random intercept per hemisphere, `(cond|hemID)`, and
  predictions marginalised over the random effect (`settings.randomEffects`,
  `settings.marginalizeRE` in `scripts/main/run_all.m`; `trained_model.mat`
  version 1.2 with `re_cov`).
- Ablation analysis (Methods 4.9, Results 2.6, Fig. 4, Suppl. Table 2):
  distance, VTA, electric-field and rotation feature sets, whole-PLIC and
  ten-segment variants (`scripts/features`, `scripts/captures`,
  `scripts/bootstrap`).
- Hemisphere-cluster bootstrap (B = 5000, BCa) for every performance metric
  and paired model contrasts.
- Calibration (Suppl. Fig. 6), Brier skill scores, nested cross-validation of
  the PCA component count (Suppl. Fig. 5), truncated-outcome and patient-level
  random-intercept sensitivity analyses (Suppl. Table 3).
- Compact per-feature-set model exports for CapsulePredictor 0.2 (`models/`).

Repository cleanup (Stage B, 28 Oct 2026):

- Scripts regrouped under `scripts/{main,features,captures,bootstrap,figures,tables,sensitivity}`
  and renamed to the figure and table numbers of the revised manuscript
  (e.g. `fig4_ablation.m`, `fig5_mapping.m`, `suppfig3_agreement.m`,
  `supptable3_sensitivity_export.m`).
- All machine-specific data roots moved into one file, `config/data_paths.m`.
- Intermediate checkpoints moved from the repository root to
  `results/checkpoints/` (gitignored); `trained_model.mat` moved to `models/`.
- Two helpers previously taken from StimFit vendored: `logit2prob`,
  `prob2logit` (`src/utils`), `warp_tracts_to_native` (`src/mapping`).
- Two producers that existed only as interactive commands added as scripts:
  `scripts/bootstrap/ablation_pairwise_matrix.m` (Fig. 4, Suppl. Table 2b)
  and `scripts/bootstrap/ranking_all_modes.m` (Results 2.5).
- The Table 1 (cohort characteristics) script is not part of the release:
  it depends on clinical records that are not redistributed.
- Fig. 2 inset intervals are computed from the bootstrap instead of being
  hard-coded.
- Interactive figure drivers (Fig. 1, Fig. 3a, Suppl. Fig. 7) added under
  `scripts/figures/_interactive/`; 37 superseded exploratory scripts, 8 diagnostic probes and 10 unused
  functions removed (they remain in the git history before this release).
- `docs/REPRODUCING.md` added; README rewritten.

## 1.0.0 (6 May 2026) — initial release

Analysis code of the original submission.
