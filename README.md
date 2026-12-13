# NormCouple-Tx | Study reproduction

NormCouple-Tx: Certifying path stability and identifying triggers of discovery list changes in composition-adjusted bulk RNA-seq

[中文运行说明](README_CN.md) · [Code-to-result index](OUTPUT_MAP.md) · [Verification scope](VALIDATION.md).

This study package maps to five main figures, five supplementary figures, the graphical abstract and Tables S1–S23. The first five stages implement the baseline analysis. The event extension is supplied separately from the V3.0.1 archive. The V2.2.2 core is a pinned upstream dependency with different numbering.

**Submitted Table 1, Figure 2 and graphical abstract:** follow [06_events](06_events/README.md) after the baseline run. Without the event step, the earlier path overview and abstract are intermediate figures only. Pass `--event-source` when rendering the submission set. For offline checking and replotting, Supplementary File 3 provides a separate `figure_inputs` folder. The GitHub source tree contains no fitted results.

The only scientific inputs are public measurements, their sample and gene annotations, predefined panels, and the study protocol. The workflow estimates composition, fits the gene models, applies full-family BH correction, and calculates the numbers printed in the figures. It does not require the manuscript or supplementary workbook.

## First run: public blood and measured flow data

Linux shell, Git and a Conda-compatible package manager; choose a **new work directory outside this repository**. Packages are checked before an end-to-end run.

```bash
bash environment/setup.sh "$HOME/nct-envs" core
export NCT_ENVS="$HOME/nct-envs"
work="$HOME/nct-blood-flow"
bash run.sh doctor --track blood --track flow
bash run.sh all --work "$work" --track blood --track flow
"$NCT_ENVS/audit/bin/python" -B tests/compare_run.py "$work"
```

## Full research run on Linux

Use a new environment prefix, or point the variables in [run.sh](run.sh) to existing **matching** interpreters. The full upstream benchmarking engine requires the existing research R libraries (including MuSiC at commit `f21fe67f5670d5e9fca0ad7550abaae3423eb59c`, dtangle, MEAD and DESeq2). The setup script alone does not provision these specialist libraries. Set the real paths to them; do not relax the pins to make a run pass. For non-default libraries set `NCT_VOOM_LIBS` for R 4.5.3 limma/voom and `NCT_EDGER_LIBS` for the separate R 4.4.2 count-model check. Do not mix the two R library trees.

```bash
bash environment/setup.sh "$HOME/nct-full-envs" full
export NCT_ENVS="$HOME/nct-full-envs"
export NCT_BANK_R_LIBS="/data/R_library:/data/music_library"
export NCT_VOOM_LIBS="$NCT_BANK_R_LIBS"
work="$HOME/nct-full-run"
bash run.sh doctor
bash run.sh all --work "$work" --workers 12
bash run.sh combine-figures --work "$work"
"$NCT_ENVS/audit/bin/python" -B tests/compare_run.py "$work" --full
```

With no track restriction, `all` includes both moderated voom and the independent edgeR QL check. When selecting tracks explicitly, use `--with-voom` for cortex and `--with-edger` for blood to include those fits. Core fitting is Linux-only. Allow at least 35 GB for reference construction alone, plus space for count matrices and full simulation outputs. The pinned public [core source](https://github.com/fanjin2020/normcouple-tx/tree/381d49e51fabfbde47e6cb561b3374b5ed990bdf) is checked out in the external work directory; its research code runs on reconstructed inputs.

| Step | Source directory | Outputs under the work directory |
|---|---|---|
| Download | `01_download` | `raw/`: public objects, URL and SHA-256; SHA-pinned software in `software/` |
| Preprocess | `02_preprocess` | `prepared/`: donor order, sample and gene eligibility, reference signatures, estimated fractions, fixed responses, pseudobulks and measured doses |
| Analyze | `03_analyze` | `results/`: fits, simulation draws, interval bounds, independent checks and endpoint attribution |
| Export | `04_export` | `tables/<track>/index.csv` with output file, source file and verified row count; compact numerical tables |
| Baseline figures | `05_figures` | `combine-figures` assembles the baseline plates in `paper_outputs/`. |
| Event analysis | `06_events` | Isolate transitions, test local triggers and controls, export Tables S20–S23, then render the submitted figure set below. |

**Redraw from a completed run.** Use the pinned plotting interpreter (Matplotlib 3.10.1, NumPy 2.2.6, SciPy 1.15.3). The following checks the native input receipts and writes the eleven figures and their supporting numerical CSVs to a separate directory. It does not refit models or read the paper, workbook or existing figures.

```bash
"$NCT_PLOT_PYTHON" -B 05_figures/draw.py artwork "$work/results" "$work/artwork" --verify-seals --event-source "$events/source"
```

The completed run must include cortical voom fits. Set `events` to the independent event output directory from stage 06. The event inputs are in `$events/source/`. The baseline `source_data/` includes one sufficient minimum ASCL1 peer set, not necessarily the only one.

To run only one step, replace `all` with `download`, `preprocess`, `analyze`, `export` or `figures`. Keep the same work path, track selection and analysis options. Completed stages are reused only if their code, dependencies and output hashes still match. A missing or changed prerequisite is an error. `--mirror DIR` reuses unchanged **public inputs** only. For offline full runs also stage the pinned Git checkout and the upstream engine's checksum-verified public GEO inputs. Do not upload the work directory to GitHub.

For nested server caches, add `--cache-root /path/to/old/data` to `download` or `all`. Both local and upstream filenames are recognized; candidates must match the deposit SHA-256. Inventory without network or writes to the old cache: `python 01_download/cache.py --cache-root /path/to/old/data --output cache_report.json`. Local paths used are recorded under the new work directory. `--full` in the post-fit comparison requires all eight tracks, voom, edgeR, and all eleven paper graphics; a partial analysis cannot pass it.

| Track | Public data and analysis |
|---|---|
| `cortex` | GSE125583 and the LIBD/SEA-AD references. Rebuild train-only signatures, estimate all four normalization variants, fit HC3 and optionally voom, and run path comparisons. Continuous certificates for both interpolation geometries use LIBD; SEA-AD is a grid sensitivity analysis. |
| `mixtures` | GSE174367 single nuclei and assayed paired LIBD libraries. Rebuild pseudobulks and gene-specific doses, simulate held-out donors, refit broad/fixed/exclusion/true-composition arms, and calculate donor-level uncertainty. |
| `blood` | GSE112087 and GSE60424. Resolve donors and flow cells, estimate composition, fit and decompose discoveries, check continuous paths, run orientation/angle simulations and optionally refit QL endpoints. |
| `public-blood` | GSE72509, GSE171110 and GSE154918. Locks GSE112087 candidates before external comparison. Automatically runs the primary blood track. |
| `flow` | GSE193141 expression and paired flow measurements; recompute age-aligned composition differences and gene-slope differences. |
| `renal` | GSE65391 and GPL10558. Reconstruct within-person comparisons, compartment fractions and bounds. |
| `physical` | GSE64098 physical RNA mixtures. Fit both NCBI and submitter count quantifications with independent R checks. |
| `core` | Full pinned nine-stage research benchmark, including MuSiC and clinical count probes; directly supplies supplementary power and four-workflow probe panels. |

The schema and presets, random seeds, distribution cutoffs, and package-defined constants are fixed inputs, not fitted results. Regression fingerprints in `tests/` are consulted only **after** analysis. Run the software tests with `python -B -m unittest discover -s tests -v`.

The combined output includes `paper_outputs/endpoint_peer_comparison.csv`. Counts are computed from native summaries of the six endpoint pairs. A crossing needs peer changes when substituting only the focal gene's alternative raw p value is insufficient. The pooled row counts crossing events across fitted pairs, not distinct genes. To regenerate only this summary from already verified fits:

```bash
"$NCT_ENVS/audit/bin/python" -B 04_export/tables.py "$work/results" "$work/endpoint_peer_comparison.csv"
```
