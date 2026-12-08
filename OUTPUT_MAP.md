# From the supplementary workbook to native results

The workbook is not an input. To reproduce a number, select the matching worksheet and block below. Locator rows mark the area immediately above each block's column headings. Paths are relative to `WORK/results/` unless prefixed with `../`. The exporter writes its table index under `WORK/tables/<track>/`. Long-form output can contain additional rows or columns beyond a displayed table.

| Worksheet | Locator row(s) | Computed output(s), in workbook order |
|---|---|---|
| S1: paired-library dose and panel accuracy | 6, 22 | `mixtures/TableS22.csv`; `mixtures/TableS28.csv` |
| S2: exposure-aligned error and global-null FDR | 6, 30 | `mixtures/scenario_points.csv`; `mixtures/scenario_correlations.csv` |
| S3: normalization, power and error control | 6, 76, 94, 105, 117, 187 | `core/TableS2.csv`; `core/mechanism.csv`; `../paper_outputs/tradeoffs.csv`; `core/TableS8.csv`; `core/TableS17.csv`; `mixtures/TableS30.csv` |
| S4: direct and indirect reuse in cortex | 6, 46, 82, 102 | `core/TableS19.csv`; `core/TableS13.csv`; `core/TableS20.csv`; `cortex/TableS27A.csv` |
| S5: coefficient and precision substitutions | 6, 20, 42, 56, 78 | `cortex/{LIBD,SEAAD}/hc3/{four_workflows,four_workflow_classes}.csv`; the corresponding files under `voom/`; `core/TableS10.csv` |
| S6: size of the cortical switch and mixture probe | 6, 24 | `cortex/clinical_projection.csv`; `mixtures/benchmark_summary.csv` |
| S7: whole-blood comparisons | 6, 14 | `blood/{all59,shared_flowcell47}/summary.csv` and `four_workflow_classes.csv` |
| S8: minimum peer replacements | 3 | `peer_summary.csv` in each fitted blood or cortex endpoint directory |
| S9: three-component decision attribution | 3 | `attribution.csv` in each of the same endpoint directories |
| S10: matched-RMSE orientation | 3 | `blood/orientation/direction_paired_contrasts.csv` and `direction_geometry.csv` |
| S11: angle and dose sweep | 3 | `blood/angle/angle_summary.csv` |
| S12: flow and age-aligned discrepancies | 3 | `flow/external_composition.csv` |
| S13: cortical grids and matched PBMC gene slopes | 6, 15, 27 | `cortex/LIBD/paths/comparison.csv`; `flow/external_contrasts.csv`; `flow/external_intervals.csv` |
| S14: linear fraction and log-ratio path stability | 6, 12, 17, 29 | `cortex/LIBD/paths/logratio/{path_totals,joint_totals}.csv`; `cortex/{LIBD,SEAAD}/paths/geometry_overlap.csv`; `cortex/LIBD/paths/logratio/independent_R.csv` |
| S15: public cohorts, reference sensitivity and adjacent crossings | 6, 16, 23, 35 | Grids: `cortex/{LIBD,SEAAD}/paths/grid.csv`, `public-blood/<cohort>/grids.csv`, `renal/renal16_oracle_grid.csv`, `blood/path/path_summary.csv`. Bounds: `blood/continuous/continuous_checks.json` and `renal/continuous_renal.json`. Blood path totals and local crossings: `blood/path/{path_summary,path_local_summary}.csv` |
| S16: individual cortical genes on both paths | 5 | `cortex/LIBD/paths/logratio/{both_paths,gene_classes}.csv.gz` |
| S17: individual endpoint gains and losses | 5 | `decisions.csv.gz` and `peer_witnesses.csv` in each fitted blood or cortex endpoint directory; match by gene identifier |

Use the measured endpoints for the specified reference, not a substitute cohort. Cortex has separate HC3 and voom endpoint directories; blood has separate all-donor and shared-flow-cell directories. The renal path fits a within-person intercept.

The focal-p comparison in Section 3.2 is produced by `04_export/tables.py` as `WORK/paper_outputs/endpoint_peer_comparison.csv` when assembling the main outputs. It aggregates the six native `peer_summary.csv` files indexed by Table S8 and can be checked against the gene-level records underlying Table S17.

| Figure | Numerical producer |
|---|---|
| 1 | Explanatory schematic in `05_figures/framework.py`; no fitted quantities. |
| 2 | `03_analyze/paths/run_paths.py`, `curve.R`, LIBD interval classifications and the fitted gene trajectory. |
| 3 | Six fitted HC3/voom endpoint comparisons in `decisions.R` and `peer_budget.py`. |
| 4 | Raw-count held-out simulations in `mixtures/brain.py` plus the matched-geometry blood simulation in `orientation.R`. |
| 5 | `flow_composition.R` and `flow_slopes.R` with primary flow measurements. |
| S1 / S5 | Full reference benchmark (`core`): freshly fitted mechanism contrasts and paired cross-method simulations. |
| S2 | `scenarios.R` resummarizes donor-level fits, including the true-composition control calculated on each simulated response. |
| S3 / S4 | `orientation.R` and `angle_scan.R` generate the simulations, including the RMSE values used for the angle-scan legend. |
| Graphical abstract | Uses the fitted curve, the actual grid tally and the recomputed held-target peer witness. |
