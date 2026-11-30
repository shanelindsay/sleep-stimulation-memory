# Sleep stimulation and declarative memory meta-analysis

Data and R code for "Neither Electrical nor Acoustic Stimulation During Sleep Reliably Enhances Declarative Memory: A Meta-Analysis" (41 samples from 39 reports, N = 798). See the paper and supplement for search, eligibility, and methods details.

## Files

- `data/retention_tasks.csv`: task-level declarative retention inputs, study characteristics, and moderators (48 primary tasks across 41 samples + 3 sensitivity rows).
- `data/crossover_raw_vs_change.csv`: study-level raw vs. overnight change correlations for 7 within-participant acoustic datasets from Harlow et al. (2023; https://osf.io/8b49k/).
- `data/eeg_contrasts.csv`: windowed oscillatory EEG contrasts (150 contrasts across 29 samples).
- `data/brain_behaviour_correlations.csv`: study-reported correlations across participants between oscillatory EEG and declarative retention (77 rows across 18 samples supplying numeric coefficients, bounds, or zero-imputed qualitative paired nulls).
- `scripts/analysis.R`: runs all frequentist models, sensitivities, null simulation, EEG/correlation analyses, power calculations, and figures.
- `scripts/robma_analysis.R`: fits the 10 RoBMA ensembles (sample-size precision and ordinary SE).
- `CODEBOOK.md`: column definitions, native units, and missing-value rules.
- `env/`: pinned conda/micromamba environment (`environment.yml`) and the `RoBMA` `sei_bias` patch.

## How to run

Run from the root of this directory (tested on Linux x86_64 with R 4.5.3 and JAGS 4.3.2). Create and activate the pinned environment:

```bash
micromamba env create -f env/environment.yml
micromamba activate sleep-stimulation-memory
```

### Main analyses and figures

Needs R with `metafor`, `ggplot2`, `scales`, and `ragg`:

```bash
Rscript scripts/analysis.R
```

Takes ~25 seconds and writes CSVs to `outputs/results/` and plots to `outputs/figures/`:

- Figures 2-3 (forest plots): `outputs/figures/electrical_forest.*` and `acoustic_forest.*`
- Figure 4 (publication-year meta-regression): `outputs/figures/year_regression.*`
- Figure 5 (observed vs. null-selection funnel): `outputs/figures/observed_vs_null_funnel.*`
- Figure 6 (windowed EEG and matched retention): `outputs/figures/eeg_windows.*`
- Figure 7 (within-participant sample-size curves): `outputs/figures/crossover_power.*` (with `outputs/results/empirical_crossover_r.csv` and `crossover_power_summary.csv`)
- Primary and sensitivity retention models (main text, Table S4): `outputs/results/retention_models.csv`, `modality_contrasts.csv`, `task_moderators.csv`, `year_regressions.csv`, `small_study_tests.csv`, `null_selection_simulation.csv`
- EEG windows and brain-behaviour models (Table S6): `outputs/results/eeg_window_pools.csv`, `eeg_memory_regressions.csv`, `brain_behaviour_models.csv`

(Figure 1 PRISMA flow and formatted manuscript tables are rendered in the paper and supplement.)

### RoBMA models

Run `scripts/analysis.R` first. Needs JAGS (4.3.2) and our `RoBMA` fork (`4.0.0.9001`, which adds `sei_bias` to keep sample-size precision separate from sampling variance; diff against `RoBMA` 4.0.0 in `env/robma-sei-bias-144721c6.patch`). Inside the activated `sleep-stimulation-memory` environment, install the patched `RoBMA` package:

```r
remotes::install_github("shanelindsay/RoBMA@144721c6d8886485d776baddcefd0f234226e5dd", dependencies = FALSE, upgrade = "never")
```

Then run (uses POSIX `parallel::mclapply` across available CPU cores on Linux/macOS):

```bash
Rscript scripts/robma_analysis.R
```

Writes `outputs/results/robma_summary.csv` and `outputs/results/robma_fits.rds`.

## Licence

Code is MIT, data and docs are CC BY 4.0, and the `RoBMA` patch is GPL-3. See `LICENSE`.
