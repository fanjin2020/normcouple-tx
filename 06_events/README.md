# Local triggers and returns of the BH list

This stage supplies the event analysis for Table 1, Tables S20–S23, Figure 2 and the graphical abstract. It extends, but is not included in, the archived V3.0.1 baseline (doi:10.5281/zenodo.25094379). No new archival DOI is claimed.

## Inspect the submitted evidence

Run from the paper_analysis directory in Supplementary File 3. The adjacent figure_inputs folder contains six aggregate or gene-level CSVs; there are no donor-level matrices. GitHub-only users generate those CSVs from the baseline below. No network or third-party package is needed for the first check.

```bash
python -B 06_events/check.py --source ../figure_inputs
"$NCT_PLOT_PYTHON" -B 06_events/figures.py --source ../figure_inputs --out ../event_artwork
```

The pinned plot interpreter uses Python 3.12, Matplotlib 3.10.1, NumPy 2.2.6 and SciPy 1.15.3. The checker reconstructs grid counts by parity of gene transitions within each grid interval. It checks membership sets, flanking positions and triggers, return durations, summaries and the rank threshold for the worked example. It does not independently fit a model. The figure command writes PDF and PNG. Optionally supply `--baseline "$work/paper_outputs"` to carry over the other nine plates from the corresponding baseline run.

## Refit and verify

Use Linux. Run the main workflow described in the parent README, including at least the cortex and blood tracks and their native receipts. Preserve the raw, prepared and results directories. Use the baseline Rscript 4.4.2, including its installed libraries, and two independent Python 3.12 environments. Do not install these packages over the baseline or plot environments.

```bash
python3.12 -m venv ../event_env
python3.12 -m venv ../timer_env
../event_env/bin/python -m pip install -r 06_events/requirements.txt
../timer_env/bin/python -m pip install -r 06_events/timing-requirements.txt
# work = completed baseline, events = NEW separate output path
events="$(dirname "$work")/event_run"
../event_env/bin/python -B 06_events/run.py --work "$work" --out "$events" --bench-python ../timer_env/bin/python --rscript "$(command -v Rscript)" --check-only
../event_env/bin/python -B 06_events/run.py --work "$work" --out "$events" --workers 2 --bench-python ../timer_env/bin/python --rscript "$(command -v Rscript)"
python -B 06_events/check.py --source "$events/source"
"$NCT_PLOT_PYTHON" -B 06_events/figures.py --source "$events/source" --out "$events/plots"
```

Pass the virtual environment’s own `bin/python` to `--bench-python`, not its resolved symlink target. The preflight prints each executable and environment prefix and checks Python 3.12 and the package pins in both requirements files, the baseline receipts and ten raw hashes. The timing environment uses NumPy 2.3.5; the event environment uses NumPy 2.5.1. The `--check-only` command creates no event output directory.

An existing event directory is rejected. A fresh numerical replay does not consult the archived figure inputs. The driver copies the analysis modules to an isolated run tree, pins their hashes, rechecks the sample and family axes, and runs both cohorts sequentially. The worker limit controls block construction and isolation, not numerical library threading (one thread). The submission benchmark uses one core and no cached event tiles. Elapsed times vary by machine.

To render the full submitted set **from a complete eight-track run** including cortical voom, use a new output directory:

```bash
"$NCT_PLOT_PYTHON" -B 05_figures/draw.py artwork "$work/results" "$events/artwork" --verify-seals --event-source "$events/source"
```

Without the event source the baseline program deliberately produces the earlier Figure 2 and graphical abstract. Do not substitute them for the final event figures.

## Audit trail

- `blood/`: rebuild 59 donors from adjudicated samples and matched lanes. Independent R refits and interval arithmetic verify linear and normalization-input paths. The isolated CSVs, not the floating-point screening files with residual gaps, supply the final brackets.
- `cortex/`: check 288 donors, the fixed 16,161-gene family, expression, design and endpoints. Independent SVD, R, interval and close-bracket checks cover linear and log-ratio paths. The initial six-bisection method left two exclusions unresolved; an extra subdivision of that method also resolves them.
- `validation/`: analytical controls, finite rank enumerations, direct grid refits, coordinate extremes on both sides of each event, and a serial timing protocol. A unique trigger is not forced at a tie.
- `collect.py`: exports paths, timing and controls for S20, events for S21, returns for S22 and 155 fresh full-family fits for S23. Time is a dimensionless interpolation coordinate except in the benchmark. IDs are NCBI Gene IDs for cortex and Ensembl IDs for blood.
- `example_audit.R`: refits all 155 positions with a different omitted fraction, verifies complete lists using native BH, and checks necessity and sufficiency at the two plotted transitions. The output is `validation/reports/example_check.csv`.

Counts refer to fitted decisions, not true biological effects. The two paths per cohort share donors. A return requires equality of sets, not merely equality of sizes. Member monotonicity is local. The numerical checks do not guarantee detection of arbitrary tangencies, ties or changes on unexamined paths.

