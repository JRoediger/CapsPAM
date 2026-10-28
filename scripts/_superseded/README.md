# Superseded analysis scripts

Scripts in this folder were written during the revision of the manuscript
(August to October 2026) and explored alternatives that the paper does not
report: earlier candidates for Fig. 4, volume-conductor comparisons
(homogeneous / SynthSeg / SPM), distance-feature transforms, angle-only and
combined geometric models, zero-random-effect calibration contrasts,
decision-curve analysis, patient-level bootstrap clustering, ring versus
segmented contacts, and the point-estimate version of Suppl. Table 3.

They are kept for the record only:

- they are **not on the MATLAB path** (`setupPath.m` skips this folder),
- they still use the pre-cleanup layout (checkpoints in the repo root,
  `repoRoot = fullfile(..., '..')`, hard-coded data roots) and will not run
  without edits,
- their numbers do not appear in the manuscript, the supplement or the
  response to the reviewers.

Every result the paper reports is produced by the scripts under
`scripts/{main,features,captures,bootstrap,figures,tables,sensitivity}`;
see `docs/REPRODUCING.md`.
