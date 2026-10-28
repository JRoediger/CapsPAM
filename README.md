# CapsPAM

Analysis code for:

> **Biophysical modeling of corticospinal tract activation predicts motor contractions in subthalamic deep brain stimulation**
> Roediger J, Butenko K, Krämer AP, Sahin IA, Behnke JK, Oxenford S, Schikora J, Perales M, Tuncer MS, Picht T, Al-Fatly B, Dembek TA, Schneider GH, Kühn AA.
> *npj Digital Medicine*, 2026 (under review, revised version).

MATLAB pipeline of the hybrid biophysical-statistical framework that predicts the probability of stimulation-induced motor contractions in subthalamic deep brain stimulation: OSS-DBS pathway activation modeling of the posterior limb of the internal capsule (PLIC), divided into ten segments, feeds a logistic generalized linear mixed-effects model (GLME) on principal components of the segment activation profiles, evaluated by leave-one-patient-out cross-validation.

The user-facing toolbox that applies the trained models to new Lead-DBS patient reconstructions is released separately as **CapsulePredictor** ([10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)).

---

## What ships in this repository

| Path | Content |
|---|---|
| `scripts/main/run_all.m` | primary pipeline: data loading, diameter weighting, PCA, GLME, LOOCV, headline metrics, writes `models/trained_model.mat` |
| `scripts/features/` | feature extraction for the ablation analysis (segment distance, VTA, electric field, electrode rotation) from Lead-DBS reconstructions and OSS-DBS field solutions |
| `scripts/captures/`, `scripts/bootstrap/` | out-of-fold predictions of every model specification and the hemisphere-cluster bootstrap (B = 5000, BCa) behind every confidence interval |
| `scripts/figures/`, `scripts/tables/`, `scripts/sensitivity/` | one script per figure, table and sensitivity analysis, named by the item number of the revised manuscript (`fig2_panels.m`, `fig4_ablation.m`, `fig5_mapping.m`, `suppfig3_agreement.m`, `supptable2_ablation.m`, ...) |
| `scripts/figures/_interactive/` | drivers of the scene figures (Fig. 1, Fig. 3a, Suppl. Fig. 7) that require an open Lead-DBS session |
| `scripts/_superseded/` | exploratory scripts of the revision whose results are not reported (kept for the record, not on the path) |
| `src/` | library: PCA, GLME fitting and LOOCV, axon-diameter weighting, threshold interpolation, metrics, back-projection, feature helpers, figure helpers |
| `config/data_paths.m` | the only place with machine-specific data locations |
| `models/trained_model.mat` | fitted GLME (fixed effects, covariance, random-effect covariance), PCA loadings, threshold calibration, metadata; no patient data |
| `models/{pam,vta,efield,distance}.mat` | compact per-feature-set exports for CapsulePredictor 2.0 (`scripts/main/export_models_for_capsulepredictor.m`) |
| `reference_data/FirminLilacHistogram.mat` | axon-diameter distribution (Firmin et al. 2014, *J Neurophysiol*) used for diameter weighting |
| `tests/` | `verify_trained_model_marginalisation.m` (inference path), `test_paper_numbers.m` (headline numbers against the manuscript) |
| `docs/REPRODUCING.md` | run order, runtimes, data requirements |

---

## Inspecting the trained model

`models/trained_model.mat` ships in a **compact form** that does not embed training data:

| Field | Shape | Meaning |
|---|---|---|
| `glme_coef`, `glme_coef_names` | 12 × 1 | fixed-effect estimates (`(Intercept)`, `cond`, `Amplitude`, `PCAtract_1..4`, `cond:...`) |
| `glme_cov` | 12 × 12 | covariance of the fixed-effect estimates |
| `re_cov`, `re_cov_names` | 2 × 2 | covariance of the `(cond|hemID)` random effect, `[(Intercept), cond]` |
| `marginalizeRE` | logical | predictions integrate over the random effect (Gauss-Hermite), as in the paper |
| `pca_coeff`, `pca_mu` | 10 × 4, 1 × 10 | PCA loadings and mean (segment order `CSTd_1..CSTd_10`) |
| `cal_lm_coef` | 2 × 1 | `[intercept; slope]` of the threshold calibration |
| `metadata` | struct | version, cohort sizes, MATLAB version, license |

```matlab
run setupPath
m = load('trained_model.mat');
disp(table(m.glme_coef_names, m.glme_coef))   % the fixed effects of Suppl. Table 1
disp(m.metadata)
```

The inference path is `src/prediction/predict_core.m`; `tests/verify_trained_model_marginalisation.m` checks it against the paper's cross-validated predictions.

---

## Reproducing the paper

Requirements:

1. **MATLAB R2024a** or later with the Statistics and Machine Learning Toolbox. The feature-extraction and slice-rendering scripts additionally need **Lead-DBS v3** (develop branch) on the path and SPM12 (installed with Lead-DBS); the Image Processing and Signal Processing Toolboxes are pulled in through Lead-DBS.
2. **The cohort data**, which are not redistributed (see Data availability). After the data transfer, set the locations in `config/data_paths.m`. The primary pipeline and all table and figure scripts need only the pre-computed PAM tables and the clinical research forms under `DATA_ROOT` plus three small files in `reference_data/` (`PatTable_intraop.mat`, `IntravsPostLokas_all.mat`, `cohort_sex.csv`; `PatOverview_final.mat`, `postop_cohort_filter.txt`, `manual_threshold_overrides.csv` are optional auxiliaries delivered with the data).

Then, from the repository root:

```matlab
run setupPath
run scripts/main/run_all
```

Expected console output (primary model, `settings.randomEffects = 'cond|hemID'`; the originally published fixed-effects numbers in brackets are reproduced with `settings.randomEffects = 'none'`):

| Test set | AUC | COD (%) | MAE (mA) |
|---|---|---|---|
| Postoperative sub-cohort | 0.973 [0.97] | 38.3 [35.3] | 0.59 [0.59] |
| Intraoperative cohort | 0.946 [0.95] | 31.6 [30.9] | 0.83 [0.84] |

Every figure, table and sensitivity script runs on its own; the full run order, the checkpoints the scripts exchange through `results/checkpoints/`, and the runtimes (a few seconds to 10.5 h) are listed in `docs/REPRODUCING.md`.

---

## Repository structure

```
setupPath.m                    adds config/, src/, scripts/*, tests/, models/ to the path (session only)
config/data_paths.m            data locations (edit once)
scripts/main/                  run_all.m, export_models_for_capsulepredictor.m
scripts/features/              distance, VTA, electric-field and rotation features (ablation analysis)
scripts/captures/              out-of-fold predictions per model specification (shards)
scripts/bootstrap/             hemisphere-cluster bootstrap, pairwise contrasts, ranking CIs, calibration CIs
scripts/figures/               fig2_panels, fig4_ablation, fig5_mapping(+_slices), suppfig2..suppfig8
scripts/tables/                table1_demographics, supptable1_glm_coefficients, supptable2_ablation, supptable3_sensitivity_export
scripts/sensitivity/           censoring counts, dysarthria frequency, patient-level random intercept, observed-steps check
scripts/_superseded/           exploratory scripts not reported in the paper (not on the path)
src/{modeling,prediction,evaluation,mapping,figures,utils}/
models/                        trained_model.mat, CapsulePredictor exports
reference_data/                Firmin histogram (shipped); cohort files placed here after the DTA (ignored)
results/                       all outputs (ignored); results/checkpoints/ holds the intermediate .mat files
tests/, docs/
```

---

## Caveat

This repository contains research analysis code, not a clinical-application tool. For applying the trained model to new patient data, use **CapsulePredictor** ([10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)), which carries the appropriate research-use disclaimers. The model was trained on a single-centre Charité Berlin cohort; external centres should recalibrate with their own data before any further use.

---

## Citation

If you use this code or the trained model, please cite the accompanying paper:

> Roediger J, Butenko K, Krämer AP, Sahin IA, Behnke JK, Oxenford S, Schikora J, Perales M, Tuncer MS, Picht T, Al-Fatly B, Dembek TA, Schneider GH, Kühn AA. Biophysical modeling of corticospinal tract activation predicts motor contractions in subthalamic deep brain stimulation. *npj Digital Medicine*, 2026 (under review).

Machine-readable citation metadata is provided in `CITATION.cff`.

---

## Data availability

The individual-patient clinical and imaging data underlying this study contain sensitive health information and cannot be shared publicly under applicable data protection regulations (EU GDPR; ethics approval EA4/230/21, Charité – Universitätsmedizin Berlin). De-identified data sufficient to reproduce the main analyses are available from the corresponding author upon reasonable request, subject to approval by the local ethics committee and the execution of a data transfer agreement with Charité.

The PLIC tract used in the modeling pipeline is openly available as part of the FOCUS atlas (Friedrich et al. 2026) and bundled with CapsulePredictor.

---

## License

PolyForm Noncommercial 1.0.0 — see [LICENSE](LICENSE).

---

## External dependencies

- **Lead-DBS** — electrode localisation, brainshift correction, MNI-space reconstruction, coordinate warps. Neudorfer et al. 2023, *NeuroImage* — [doi:10.1016/j.neuroimage.2023.119862](https://doi.org/10.1016/j.neuroimage.2023.119862)
- **OSS-DBS v2** — pathway activation modeling. Butenko et al. 2020, *PLOS Computational Biology* — [doi:10.1371/journal.pcbi.1008023](https://doi.org/10.1371/journal.pcbi.1008023)
- **CapsulePredictor** — application toolbox built on the trained model from this repository — [doi:10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)
- Two small helpers (`logit2prob`, `prob2logit`, `warp_tracts_to_native`) were taken over from StimFit (Roediger et al. 2022) and are included in `src/` with provenance headers.
