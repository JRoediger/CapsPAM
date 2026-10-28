# Exported models for CapsulePredictor 0.2

Written by `scripts/main/export_models_for_capsulepredictor.m`. One file per
feature set of the ablation ladder (Methods 4.9, Suppl. Table 2a), each the
full-data fit of the paper's primary pipeline with only the ten predictors
exchanged: PCA (4 components, fitted on all rows), GLME with logistic link,
`cond*Amplitude + cond*PCAtract_1..4 + (cond|hemID)`, Laplace.

| File | Ten features per PLIC segment | Unit |
|---|---|---|
| `pam.mat` | Firmin-weighted percent activated fibres (OSS-DBS pPAM) | % |
| `vta.mat` | percent of fibres with peak field >= 200 V/m | % |
| `efield.mat` | mean per-fibre peak field magnitude | V/m |
| `distance.mat` | minimum contact-to-segment distance | mm |

Fields: `feature_set`, `glme_coef`, `glme_coef_names`, `glme_cov`, `re_cov`,
`re_cov_names`, `marginalizeRE`, `marginalize_method`, `pca_coeff`, `pca_mu`,
`feature_recipe`, `metadata`, `golden`, `fixtures`; `pam.mat` additionally
carries `cal_lm_coef` (threshold calibration, optional). `golden` is a 1x8
struct array (`feat` 1x10 in natural Seg_I..X order, `amplitude`, `prob`,
`ci_low`, `ci_up`, `eta`, `se`, `cond`) for CapsulePredictor's self-test;
`fixtures` holds data-free feature fixtures with CapsPAM-computed
expectations. No patient data: the golden rows are feature percentiles, not
observations. `SHA256SUMS` lists the SHA-256 of each file's bytes, which is
what CapsulePredictor records as ModelHash.

`pam.mat` reproduces `models/trained_model.mat` exactly (checked by the export
script). `pca_coeff` and `pca_mu` are in CSTd_1..CSTd_10 order, as in
`models/trained_model.mat`; CapsulePredictor's engines deliver Seg_I..Seg_X and
`predict_capsule.m` flips (CSTd_k = Seg_(11-k)).
