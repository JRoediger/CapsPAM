# Reproducing the paper with CapsPAM 1.1.0

Every number, figure and table of the revised manuscript (Roediger et al., npj
Digital Medicine, revision of October 2026) maps to one script below. Scripts
exchange intermediate results through `results/checkpoints/` (gitignored
`.mat` files); the chain is listed in run order. Runtimes were measured on a
Windows 11 workstation, MATLAB R2024a, in `-batch` mode (one LOOCV arm with 42
patient folds and the `(cond|hemID)` model takes about 1 min for the
postoperative and 4 min for the intraoperative test set).

Before anything: edit `config/data_paths.m`, then `run setupPath` from the
repository root. Every script can also be started on its own (each runs
`setupPath` itself) with `run scripts/<folder>/<name>`.

## 1. Primary model and headline numbers (minutes)

| Script | Produces | Paper items | Runtime |
|---|---|---|---|
| `scripts/main/run_all.m` | `models/trained_model.mat`, console metrics, `res_post` ranking table | Results 2.3, 2.4, 2.5 (point estimates), 2.8 peak segment | 6 min |
| `tests/verify_trained_model_marginalisation.m` | `results/trained_model_v12_verification.mat` | inference path = LOOCV predictions | 1 min |
| `tests/test_paper_numbers.m` | pass / fail per headline number | – | seconds (after the table scripts) |

## 2. Features for the ablation analysis (needs Lead-DBS, BIDS reconstructions, OSS-DBS field solutions; 10–60 min each)

| Script | Writes to `results/checkpoints/` | Used by |
|---|---|---|
| `scripts/features/distance_scaffold.m` | `supp_wpa_distance_train2_features.mat` (row scaffold) | VTA extraction |
| `scripts/features/distance_tip_correction_features.m` | `supp_distance_tipcorrected_features.mat` (ten-segment and whole-PLIC distance) | captures |
| `scripts/features/vta_intraop_features_allvcm.m`, `vta_postop_features_allvcm.m` | `supp_vta_fibermax_spm_intraop.mat`, `supp_vta_fibermax_spm_postop_reextract.mat` (per-fibre peak field; VTA at 200 V/m and mean field are derived from it) | captures, Suppl. Fig. 7 |
| `scripts/features/electrode_rotation.m` | `supp_wpg_orientation_results.mat` (facing angle of directional contacts) | `rotation_masked_features.m` |
| `scripts/features/rotation_masked_features.m` | `supp_combined_full_masked_features.mat` (masked sine / cosine terms) | captures (rotation rung) |

## 3. Out-of-fold predictions (captures; 15–30 min per shard)

| Script | Invocation | Writes |
|---|---|---|
| `scripts/captures/ablation_capture_preds.m` | `matlab -batch "SHARD=k; run('scripts/captures/ablation_capture_preds.m')"`, k = 1, 2, 3, 6 | `supp_ablation_preds_mre_shard{1,2,3,6}.mat` (PAM, distance, VTA, field, whole-PLIC and ten-segment, amplitude only) |
| `scripts/captures/ablation_capture_preds2.m` | `SHARD=4` (rotation), `SHARD=5` (homogeneous conductivity, not in the paper) | `supp_ablation_preds_mre_shard{4,5}.mat` |
| `scripts/captures/wpd_truncation_capture.m` | `SHARD=1` (full outcome), `SHARD=2` (observed responses only) | `supp_wpd_truncation_preds_mre_shard{1,2}.mat` |
| `scripts/captures/wpe_marginalize_capture.m` | – | `supp_wpe_marginalize_preds.mat` (marginalised vs zero-effect predictions) |

Shard 2 of the ablation capture (`seg_PAM_*` cells) is the canonical
out-of-fold prediction set of the primary model used by Fig. 2, Suppl. Fig. 6,
the censoring counts and the ranking analyses.

## 4. Bootstrap and contrasts (B = 5000 hemisphere-cluster resamples, BCa; 1–30 min each)

| Script | Writes | Paper items |
|---|---|---|
| `scripts/bootstrap/ablation_bootstrap.m` | `supp_ablation_bootstrap_results_mre.mat` | all AUC / COD / MAE intervals (Results 2.3–2.6, Fig. 2 insets, Suppl. Table 2a) |
| `scripts/bootstrap/ablation_pairwise_matrix.m` | `supp_ablation_pairwise_matrix.mat` | paired differences (Fig. 4, Suppl. Table 2b, Results 2.6) |
| `scripts/bootstrap/wpe_brier_forest.m` | `supp_wpe_brier_forest.mat` | Brier skill scores (Suppl. Table 2) |
| `scripts/bootstrap/ablation_ranking_cis.m` | `supp_ablation_ranking_cis.mat` | within-level ranking column (Suppl. Table 2a) |
| `scripts/bootstrap/ranking_all_modes.m` | `supp_wpe_ranking_all_modes.mat` | eight ranking accuracies with CI and p (Results 2.5, Fig. 3c) |
| `scripts/bootstrap/wpe_final_numbers.m` | `supp_wpe_final_numbers.mat` | calibration slope and Brier intervals (Results 2.3) |
| `scripts/bootstrap/supptable3_sensitivity_bootstrap.m` | `results/supptable3_sensitivity/supptable3_bootstrap.mat` | Suppl. Table 3 rows i–v (23 min, refits the variants) |
| `scripts/bootstrap/wpd_truncation_bootstrap.m` | `supp_wpd_truncation_bootstrap_results_mre.mat` | Suppl. Table 3 rows vi–vii, Results 2.7 |

## 5. Tables

| Script | Output (`results/...`) | Paper item |
|---|---|---|
| `scripts/tables/supptable1_glm_coefficients.m` | `supptable1_glm_coefficients/*.csv` | Suppl. Table 1 |
| `scripts/tables/supptable2_ablation.m` | `supptable2_ablation/supptable2_ablation.csv` | Suppl. Table 2a and 2b, Results 2.6 |
| `scripts/tables/supptable3_sensitivity_export.m` | `supptable3_sensitivity/supptable3_formatted.csv` | Suppl. Table 3, Results 2.7 |

Table 1 (cohort characteristics) is compiled from the clinical records, which
are not redistributed; no script for it ships with the repository.

## 6. Figures

| Script | Output | Paper item |
|---|---|---|
| `scripts/figures/fig2_panels.m` | four open figures; console numbers (pooled and fixed-amplitude AUC, r, COD, MAE, BCa intervals) | Fig. 2, Results 2.3–2.4 |
| `scripts/figures/fig4_ablation.m` | figure; `fig4_ablation/fig4_ablation_preview.png` in batch mode | Fig. 4 |
| `scripts/figures/fig5_mapping.m`, `fig5_mapping_slices.m` | `fig5_mapping/fig5_mapping_postop.*`, `fig5_statistics_postop.csv`, slice insets | Fig. 5, Results 2.8 |
| `scripts/figures/suppfig2_sites_intraop.m`, `suppfig2_sites_postop.m` | spheres added to an open Lead-DBS MNI scene (interactive) | Suppl. Fig. 2 |
| `scripts/figures/suppfig3_agreement.m` | `suppfig3_agreement/*` | Suppl. Fig. 3, Results 2.2 |
| `scripts/figures/suppfig4_localization.m` | `suppfig4_localization/*` | Suppl. Fig. 4, Results 2.2 |
| `scripts/figures/suppfig5_pca_selection.m` | `suppfig5_pca_selection/*` (sweep cached in `r2_sweep.mat`, 50 min without cache) | Suppl. Fig. 5 |
| `scripts/figures/suppfig5_nestedcv.m` (42 folds, 10.5 h; one fold per process possible), `suppfig5_nestedcv_aggregate.m` (6 min) | `suppfig5_nestedcv/fold*.mat`, `aggregate.mat`, `fold_selections.csv` | Suppl. Fig. 5 legend (nested selection) |
| `scripts/figures/suppfig6_calibration.m` | `suppfig6_calibration/*` | Suppl. Fig. 6 |
| `scripts/figures/suppfig8_mapping_intraop.m` | `suppfig8_mapping_intraop/*` | Suppl. Fig. 8 |
| `scripts/figures/_interactive/` | see its README | Fig. 1, Fig. 3a, Suppl. Fig. 7 (interactive Lead-DBS session) |

Fig. 3b: `src/figures/draw_sensight_groupings.m`. Fig. 3c: bar chart of
`topBottomAccuracy_new` with the numbers of `ranking_all_modes.m`. Suppl. Fig. 1
(trial profile) and Suppl. Texts 1–2 are not generated by code.

## 7. Sensitivity analyses and reported counts

| Script | Paper item |
|---|---|
| `scripts/sensitivity/censoring_counts_ranking.m` | Results 2.2 censoring counts, 331 vs 326 sites, censoring-aware ranking |
| `scripts/sensitivity/dysarthria_frequency.m` | Results 2.7, 55 of 176 contacts |
| `scripts/sensitivity/wpb_patient_level_re.m` | added patient-level random intercept (likelihood-ratio test in the response to reviewers; 15 min) |
| `scripts/sensitivity/wpe_baserate_check.m` | observed-steps calibration of the primary model (response to reviewers) |

## 8. Notes

- Seeds: `rng(42, 'twister')` in every stochastic step (bootstraps, nested CV); model fitting is deterministic.
- `settings.marginalizeRE = true` (default) marginalises held-out predictions over the random effect; thresholds, COD, MAE and rankings are unaffected, AUC moves by < 1e-3, calibration and Brier scores are what change.
- The CapsulePredictor model exports (`scripts/main/export_models_for_capsulepredictor.m`) refit the four full-data models and verify them against `models/trained_model.mat` and `supptable2_ablation.csv`; the committed `models/*.mat` are hash-pinned by CapsulePredictor and are not regenerated as part of the paper reproduction.
