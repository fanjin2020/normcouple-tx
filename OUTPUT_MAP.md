# From the supplementary workbook to native results

The workbook is not an input. To reproduce a number, select the matching worksheet and block below. Locator rows mark the area immediately above each block's column headings. Paths are relative to `WORK/results/` unless prefixed with `../`. The exporter writes its table index under `WORK/tables/<track>/`. Long-form output can contain additional rows or columns beyond a displayed table.

| Supplementary table (worksheet ID in title) | Locator row(s) | Computed output(s), in workbook order |
|---|---|---|
| Table S1. Paired-library dose and panel accuracy | 6, 22 | `mixtures/TableS22.csv`; `mixtures/TableS28.csv` |
| Table S2. Exposure-aligned error and global-null FDR | 6, 30 | `mixtures/scenario_points.csv`; `mixtures/scenario_correlations.csv` |
| Table S3. Normalization, power and error control | 6, 76, 94, 105, 117, 187 | `core/TableS2.csv`; `core/mechanism.csv`; `../paper_outputs/tradeoffs.csv`; `core/TableS8.csv`; `core/TableS17.csv`; `mixtures/TableS30.csv` |
| Table S4. Direct and indirect reuse in cortex | 6, 46, 82, 102 | `core/TableS19.csv`; `core/TableS13.csv`; `core/TableS20.csv`; `cortex/TableS27A.csv` |
| Table S5. Cortical coefficient and precision substitutions | 6, 20, 42, 56, 78 | `cortex/{LIBD,SEAAD}/hc3/{four_workflows,four_workflow_classes}.csv`; the corresponding files under `voom/`; `core/TableS10.csv` |
| Table S6. Size of the cortical switch versus the mixture probe | 6, 24 | `cortex/clinical_projection.csv`; `mixtures/benchmark_summary.csv` |
| Table S7. Whole-blood comparisons | 6, 14 | `blood/{all59,shared_flowcell47}/summary.csv` and `four_workflow_classes.csv` |
| Table S8. Minimum peer-replacement counts for BH crossings | 3 | `peer_summary.csv` in each fitted blood or cortex endpoint directory |
| Table S9. Attribution of observed BH crossings to three components | 3 | `attribution.csv` in each of the same endpoint directories |
| Table S10. Paired FDR contrasts at equal RNA-fraction RMSE | 3 | `blood/orientation/direction_paired_contrasts.csv` and `direction_geometry.csv` |
| Table S11. Error orientation and dose in matched-RMSE designs | 3 | `blood/angle/angle_summary.csv` |
| Table S12. Estimated versus flow-measured PBMC composition | 3 | `flow/external_composition.csv` |
| Table S13. Cortical grid benchmark and matched PBMC gene age slopes | 6, 15, 27 | `cortex/LIBD/paths/comparison.csv`; `flow/external_contrasts.csv`; `flow/external_intervals.csv` |
| Table S14. Path certification on two cortical composition paths | A–D: 6, 12, 17, 29; E: 46 | `cortex/LIBD/paths/logratio/{path_totals,joint_totals}.csv`; `cortex/{LIBD,SEAAD}/paths/geometry_overlap.csv`; `cortex/LIBD/paths/logratio/independent_R.csv`. S14E is the analytic enclosure, described in Supplementary Note 12 and implemented in [logratio.py](03_analyze/paths/logratio.py). |
| Table S15. Public-cohort and reference comparisons | 6, 16, 23, 35 | Grids: `cortex/{LIBD,SEAAD}/paths/grid.csv`, `public-blood/<cohort>/grids.csv`, `renal/renal16_oracle_grid.csv`, `blood/path/path_summary.csv`. Bounds: `blood/continuous/continuous_checks.json` and `renal/continuous_renal.json`. Blood path totals and local crossings: `blood/path/{path_summary,path_local_summary}.csv` |
| Table S16. Cortical gene decisions on two continuous paths | 5 | `cortex/LIBD/paths/logratio/{both_paths,gene_classes}.csv.gz` |
| Table S17. Endpoint gains and losses: evidence for each gene | 5 | `decisions.csv.gz` and `peer_witnesses.csv` in each fitted blood or cortex endpoint directory; match by gene identifier |
| Table S18. Worked cortical examples: MEA1 and ASCL1 | 5, 111 | `cortex/LIBD/curve.csv` and `cortex/LIBD/hc3/{decisions.csv.gz,peer_witnesses.csv}`. The plotting stage also exports the full-family ASCL1 rank check. |
| Table S19. Public data sources and supplementary validation | A–F | Public accession index and auxiliary validation analyses in the supplementary file; these blocks are not inputs to the artwork. |

The Table S5 arm labels Baseline, Coefficient only, Precision only and Alternative correspond to `base`, `beta_only`, `se_only` and `both` in `four_workflows.csv`. The SEA-AD reference uses `SEAAD` in output paths.

Table S14D uses readable labels for the original CSV fields from [oracle.R](03_analyze/paths/oracle.R):

| Table S14D label | `independent_R.csv` field |
|---|---|
| Fitted positions checked | `positions` |
| Terminal intervals checked | `leaf_count` |
| Position–gene BH decisions evaluated | `point_gene_decisions` |
| Gene-level decision enclosure checks | `leaf_decision_enclosures` |
| Probe absolute t-statistic enclosure checks | `probe_statistic_enclosures` |
| Witness call labels rechecked | `witness_labels` |
| Maximum probe t-statistic bound violation | `maximum_probe_violation` |
| Max. absolute endpoint coefficient difference | `max_endpoint_beta_error` |
| Max. absolute endpoint SE difference | `max_endpoint_se_error` |
| Max. absolute endpoint BH q-value difference | `max_endpoint_q_error` |
| Genes certified path-stable on both paths | `stable_on_both` |
| Genes switching on either path | `switching_on_either` |
| Jointly unresolved genes | `joint_unresolved` |

Use the measured endpoints for the specified reference, not a substitute cohort. Cortex has separate HC3 and voom endpoint directories; blood has separate all-donor and shared-flow-cell directories. The renal path fits a within-person intercept.

The focal-p comparison in Section 3.2 is produced by `04_export/tables.py` as `WORK/paper_outputs/endpoint_peer_comparison.csv` when assembling the main outputs. It aggregates the six native `peer_summary.csv` files indexed by Table S8 and can be checked against the gene-level records underlying Table S17.

| Figure | Numerical producer |
|---|---|
| 1 | Cortex/LIBD prepared compositions, MEA1 full-family fitted trajectory and local decision bounds, ASCL1 endpoint coefficients, precision and peer p values. `framework.py` recomputes all eight cube vertices. |
| 2 | Linear and log-ratio gene classifications plus the packed 201-point decision grid (the 101 evenly spaced nodes are used). `figure2.py` checks both endpoints against the same gene order before tabulating first observed disagreement. |
| 3 | Six fitted HC3/voom endpoint comparisons, their cube counts and peer witnesses. `peer_figure.py` independently checks a necessary rank bound and the sufficiency of the displayed ASCL1 replacement set in the complete family. |
| 4 | Held-out count mixtures, matched-geometry blood simulations in `orientation.R`, and sampled equal-RMSE directions from `angle_scan.R`. |
| 5 | `flow_composition.R` and `flow_slopes.R`: native per-gene slopes, measured flow composition and donor bootstrap intervals. The gene distribution uses the 1,000 prespecified non-markers. |
| S1 / S5 | Full reference benchmark (`core`): freshly fitted mechanism contrasts and paired cross-method simulations. |
| S2 | `scenarios.R` resummarizes donor-level fits, including the true-composition control calculated on each simulated response. |
| S3 / S4 | `orientation.R` and `angle_scan.R` generate the simulations, including the RMSE values used for the angle-scan legend. |
| Graphical abstract | MEA1 fitted linear path; hidden entrant count from continuous linear-path classification; hybrid ASCL1 q values recomputed with the target held fixed before and after a minimum set of peer replacements. |
