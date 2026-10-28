# CapsPAM

Analysis code for:

> **Biophysical modeling of corticospinal tract activation predicts motor contractions in subthalamic deep brain stimulation**
> Roediger J, Butenko K, Krämer AP, Sahin IA, Behnke JK, Oxenford S, Schikora J, Perales M, Tuncer MS, Picht T, Al-Fatly B, Dembek TA, Schneider GH, Kühn AA.
> *npj Digital Medicine*, 2026 (under review).

This repository contains the MATLAB pipeline for the hybrid biophysical-statistical framework that predicts the probability of stimulation-induced motor contractions during deep brain stimulation of the subthalamic nucleus, by combining OSS-DBS pathway activation modeling of the posterior limb of the internal capsule (PLIC) with a logistic GLM on principal components of the segment activation profiles.

The user-facing toolbox that applies the trained model to new Lead-DBS patient reconstructions is released separately as **CapsulePredictor** ([10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)).

---

## What ships in this repository

- `scripts/run_all.m` — reproduces all primary paper metrics from the cohort data
- `scripts/supp_*.m` — reproducers for every supplementary figure and table (Suppl Fig 2–6, Suppl Tab 1–2, demographics)
- `src/` — modular implementation: PCA, GLM, leave-one-patient-out cross-validation, axon-diameter weighting, anatomical back-projection, EMG-threshold pipeline (Methods reference)
- `trained_model.mat` — fitted GLM, PCA loadings, threshold-calibration model, and metadata; can be loaded and inspected without retraining
- `reference_data/FirminLilacHistogram.mat` — empirical axon-diameter distribution (Firmin et al. 2014, *J Neurophysiol*) used for diameter weighting

---

## Inspecting the trained model

`trained_model.mat` is shipped in a **compact form** that does *not* embed the raw training data (per the manuscript's Data availability statement). The relevant fields:

| Field | Shape | Meaning |
|---|---|---|
| `glme_coef` | p × 1 | Fixed-effect coefficient estimates |
| `glme_coef_names` | p × 1 cell | Coefficient names (e.g. `(Intercept)`, `cond`, `Amplitude`, `cond:Amplitude`, `PCAtract_1`, ...) |
| `glme_cov` | p × p | Covariance matrix of the fixed-effect estimates (use for delta-method CIs) |
| `pca_coeff` | 10 × 4 | PCA loading matrix |
| `pca_mu` | 1 × 10 | PCA mean vector (subtract before projecting) |
| `cal_lm_coef` | 2 × 1 | `[intercept; slope]` of the threshold calibration linear model |
| `metadata` | struct | version, training cohort sizes, license, MATLAB version |

```matlab
run setupPath
m = load('trained_model.mat');
disp(table(m.glme_coef_names, m.glme_coef))   % reproduces Suppl. Tab. 1
disp(m.metadata)
size(m.pca_coeff)                              % 10 × 4
```

---

## Reproducing the paper

`scripts/run_all.m` is a top-to-bottom script that loads the cohort data, performs leave-one-patient-out cross-validation, prints all paper metrics, and saves the final model. Reproduction requires:

1. **MATLAB R2024a or later** + Statistics and Machine Learning Toolbox
2. **The cohort data**, which is not redistributed in this repository (see [Data availability](#data-availability) below). Once obtained, place these files at:
   - `reference_data/PatTable_intraop.mat`
   - `reference_data/PatOverview_final.mat`
   - `reference_data/IntravsPostLokas_all.mat`
   - `reference_data/Pats.xlsx` (used only by `supp_table_demographics.m`)
   - `reference_data/postop_cohort_filter.txt`, `reference_data/manual_threshold_overrides.csv`, `reference_data/firstname_to_gender.csv` — small auxiliary cohort files provided alongside the data via the DTA process; without them the pipeline still runs but small numerical / display differences may appear.
3. **The pre-computed PAM tables** referenced via the `DATA_ROOT` variable at the top of `run_all.m` (line 48 — flagged "CONFIGURE FOR YOUR SYSTEM"). These are produced by OSS-DBS simulations described in the Methods section.

With the data in place, from the repo root:

```matlab
run setupPath
run scripts/run_all
```

Expected output. The default model is the revision's primary specification,
a condition-specific random effect per electrode
(`settings.randomEffects = 'cond|hemID'`). The originally published
fixed-effects numbers are shown alongside and are reproduced exactly by
setting `settings.randomEffects = 'none'`.

| Test set | AUC | COD (%) | MAE (mA) |
|---|---|---|---|
| Postop  | 0.973 | 38.3 | 0.59 |
| Intraop | 0.946 | 31.6 | 0.83 |
| *Postop, as published* | *0.97* | *35.3* | *0.59* |
| *Intraop, as published* | *0.95* | *30.9* | *0.84* |

Each `scripts/supp_*.m` reproduces the corresponding supplementary item independently.

---

## Repository structure

```
scripts/run_all.m                Reproduces all primary paper metrics
scripts/supp_*.m                 Supp Fig 2–6, Supp Tab 1–2, demographics, dysarthria
src/modeling/                    PCA, GLME fitting, LOOCV, axon-diameter weighting
src/prediction/                  predict_core, predict_intraop, predict_postop, threshold interp
src/evaluation/                  AUC, COD/MAE, contact-level top/bottom accuracy, agreement
src/mapping/                     Back-projection of GLM coefficients onto CST segments
src/figures/                     Figure helpers (colormaps, panels, slice renderers)
src/utils/                       Data loading and model-setup utilities
reference_data/                  Firmin axon-diameter histogram; cohort .mat files placed here by user
trained_model.mat                Fitted GLME + PCA + calibration (output of run_all.m)
```

---

## Caveat

This repository contains research analysis code, not a clinical-application tool. For applying the trained model to new patient data, use **CapsulePredictor** ([10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)), which carries the appropriate research-use disclaimers.

The model was trained on a single-centre Charité Berlin cohort. External centres are recommended to recalibrate using `scripts/run_all.m` with their own data before any further use.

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

- **Lead-DBS** — electrode localisation, brainshift correction, MNI-space reconstruction.
  v3 — Neudorfer et al. 2023, *NeuroImage* — [doi:10.1016/j.neuroimage.2023.119862](https://doi.org/10.1016/j.neuroimage.2023.119862)
- **OSS-DBS v2** — pathway activation modeling. Butenko et al. 2020, *PLOS Computational Biology* — [doi:10.1371/journal.pcbi.1008023](https://doi.org/10.1371/journal.pcbi.1008023)
- **CapsulePredictor** — application toolbox built on the trained model from this repository — [doi:10.5281/zenodo.20025107](https://doi.org/10.5281/zenodo.20025107)
