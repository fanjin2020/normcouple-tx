# Verification scope

## Local event extension (Supplementary File 3)

The submitted Table 1 uses Table S20A for path and grid counts and S20B for the initial and refined classifications and timings. Supplementary Note 13 describes the independent event checks. The baseline comparison below predates this event table.

The independent event analysis used two cohorts and four paths. Table S20 distinguishes switchers, list events and individual gene transitions. The Linux validation of the numerical kernels preceded their packaging into stage 06. The extension is not part of the V3.0.1 Zenodo archive. See [06_events](06_events/README.md) for validation commands and limits. The original 101-point benchmark and the serial comparison with the event scan use different timing protocols.

## Baseline verification

A Linux run starting from 44 SHA-256-verified public inputs completed all eight analysis tracks and the nine-stage core benchmark. The core run finished 2,100 batches in stage 8 and four conditions in stage 9. The full acceptance check passed on the predecessor source fingerprint `ab1f2e04fcb35b849100b40c6ab5cf999043a4557d737ae205f85ae97af3b343`, including the voom and edgeR branches and the eleven assembled graphics.

| Result | Independent check |
|---|---|
| Baseline manuscript, Tables 1–3 | All 41 non-timing entries in the baseline tables matched the baseline rerun. This count excludes the event comparison in the submitted Table 1. |
| Cortical paths (Table S16) | Gene IDs and endpoint and path decisions matched for all 16,161 genes. The LIBD paths jointly certified 15,170 stable decisions; 991 genes switched on at least one path. SEA-AD was compared on grids. |
| Endpoint attribution (Table S17) | All 6,180 gene-by-fit-pair crossing records matched by gene ID and fitted pair, including decision direction and attribution. The maximum endpoint BH-adjusted p-value difference was below 6e-13. |
| Focal-p comparison | The native six-pair summaries give 5,022 events for which the focal p value sufficed and 1,158 needing peer changes. The full check compares this export against individual witnesses. |
| Human blood and flow | Cohort membership, endpoint counts and paired flow comparisons were regenerated. The matched flow analysis retained 141 donors; the external candidate analysis reproduced the 37 versus 39 point counts. |

The artwork is generated from the numerical results, including the cortical design, both path classifications, the eight endpoint combinations, the full-family peer-rank check, the sampled angle scan and gene-level flow comparisons. A separate local check joined all 16,161 cortical records to the workbook by gene ID, recomputed BH, and checked the quantities plotted in all five supplementary figures. Preprocessing, model fitting, inference and dependency pins were not changed. The Linux full-run receipt above belongs to the earlier source fingerprint; local artwork verification is not a new end-to-end server run. A fresh `--full` acceptance uses a new work directory.

The full rerun does not revalidate three historical supplementary checks: the Note 5 conjunction calibration simulation, the Note 5 external recurrence difference bootstrap intervals, and the Note 11 split-half count. The external recurrence point counts are distinct from their bootstrap intervals.

## How to verify

```bash
python -B -m unittest discover -s tests -v
python -B tests/compare_run.py "$work" --full
```

Run the second command in the pinned audit environment after completing all stages and combining figures. It checks the current source fingerprint, raw input and output hashes, both model branches, the full set of assembled files, and numerical agreement. A partial run without `--full` checks only the supported completed analyses.
