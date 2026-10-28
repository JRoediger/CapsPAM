# Interactive figure drivers (Fig. 1, Fig. 3a, Suppl. Fig. 7)

These figures were produced in an **interactive Lead-DBS session**, not by a
batch script: a Lead-DBS "Electrode-Scene" of the example patient was opened
in MATLAB, the PLIC segments (`PLIC_Sahin2026` connectome) were added, and the
drivers below were sent to that session through the MATLAB Engine for Python
(`matlab.engine.connect_matlab('scene')`, after `matlab.engine.shareEngine('scene')`
in MATLAB). The panels were then composed in an image editor (Fig. 1) or by
`compile_v6.py` (Suppl. Fig. 7). They are kept as the record of how the
figures were made; they do not run headless and they are not part of the
golden reproduction set.

Placeholders to fill before use: `<CAPSPAM_ROOT>` (this repository),
`<DATA_ROOT>` / `<BIDS_ROOT>` (as in `config/data_paths.m`), `<OUT_DIR>`
(panel output folder), `<FIG_OUT>` (final figure folder), `<LEADDBS_ROOT>`
(Lead-DBS installation), `<FONT_DIR>` (Arial for the PIL composition) and
`<EXTERNAL_ARCHIVE>` for one styling helper (`setdefaultsetting_efield.m`,
Methods-figure code of the original submission that is not part of CapsPAM).

| Folder | Files | Produces |
|---|---|---|
| `fig1_scene/` | `scene_loaddata.py` (loads the PAM tables into the session), `scene_addtracts.py` (adds and names the ten PLIC segments), `scene_fig1.py` (macro / meso / micro panels of the example contact at 3 mA), `fig1_micro_panel.m`, `fig1_inset_panel.m` | Fig. 1a panels |
| `fig3a/` | `fig3a.py` (needs `dPAM`, `ovPAM` from a LOOCV run in the session, see `scene_predictions.py`) | Fig. 3a |
| `suppfig7_scene/` | `scene_predictions.py` (PAM and VTA LOOCV predictions of the example lead → `predictions_v6.json`), `scene_vta3d.py` (3D macro view, VTA isosurface), `scene_panels_v3.py` (meso cross-sections with E-field arrows / VTA overlay), `scene_micro_v3.py` + `scene_micro_vta.py` + `fig1_micro_vta_border.m` (micro insets), `calib_gamma.py` (colour mapping), `suppfig7_colorbars.m`, `compile_v6.py` (final composition) | Suppl. Fig. 7 |

Fig. 1b (feature matrix and the PCA / GLME schematics) uses the helpers in
`src/figures/` (`plot_feature_engineering_matrix.m`, `make_panel3_pca_schematic.m`,
`make_panel3_glm_mapping.m`, `make_probability_colorbar.m`) on the `data`,
`wPAM`, `yhat` and `pcainfo` variables of a `run_all.m` session. Fig. 3b is
`src/figures/draw_sensight_groupings.m`; Fig. 3c is the bar chart of
`topBottomAccuracy_new` (numbers from `scripts/bootstrap/ranking_all_modes.m`).
Suppl. Fig. 2 is produced by `scripts/figures/suppfig2_sites_*.m` in an open
Lead-DBS MNI scene (instructions in the script headers).

The example patient is referred to by its pseudonymous study code.
