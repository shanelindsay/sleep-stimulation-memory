# Codebook

All contrasts are active minus control (positive = better retention or higher EEG under stimulation). Blank cells are either inapplicable to that design/calculation path (for example `paired_t` when means/SDs are used, pre/post SD columns outside `parallel_prepost_sd`, or `n_control` in paired EEG rows) or unreported in the primary source (`scored_items`, `t1_baseline`, `r_observed`, and `delta` when only a test statistic was reported).

## `data/retention_tasks.csv`

51 rows (48 primary tasks across 41 samples, plus Westerberg 2015 F-test and Leach 2024 sensitivity rows).

| Column | Meaning |
| --- | --- |
| `task_id` | Unique task ID |
| `sample_id` | Independent sample ID (41 primary + `leach_2024`) |
| `report_id` | Report ID (39 primary + `leach_2024`) |
| `study` | Study label |
| `year` | Publication or preprint year |
| `modality` | `electrical` or `acoustic` |
| `analysis_role` | `primary`, `sensitivity_westerberg_f`, or `sensitivity_leach` |
| `publication_status` | `peer_reviewed` or `preprint` |
| `randomised` | `1` = randomised/counterbalanced, `0` = non-randomised |
| `design` | `paired` (crossover) or `parallel` |
| `sleep_period` | `overnight` or `nap` |
| `clinical` | `1` = clinical sample, `0` = healthy |
| `population` | Sample population |
| `protocol` | Stimulation protocol |
| `so_frontal_mastoid` | `1` = ~0.75 Hz bilateral frontal-mastoid anodal NREM electrical subset |
| `so_open_loop` | `1` = open-loop subset of `so_frontal_mastoid` (excludes Cellini 2019) |
| `normalised_retention` | `1` = baseline-normalised retention scale (Cellini 2019 `percent of baseline`, Jourde 2026 `percent change`), `0` = raw T2 - T1 change |
| `task` | Memory task |
| `scored_items` | Scored items per test (m); blank if unreported |
| `t1_baseline` | `test_with_corrective_feedback`, `single_unreinforced_test`, or `criterion_then_unreinforced_test`; blank if unreported |
| `blinding` | `Double-blind`, `Single-blind`, or `Not stated` |
| `sham_procedure` | Control/sham description |
| `adaptation_sleep` | Adaptation night/nap (`Yes`, `No`, `Not stated`) |
| `sensory_awareness_check` | Post-sleep sound/stimulation awareness check |
| `calculation` | `paired_change_sd`, `paired_test_conversion`, `parallel_change_sd`, or `parallel_prepost_sd` |
| `n_active` | Analysed active N (crossover n for paired) |
| `n_control` | Analysed control N (crossover n for paired) |
| `delta` | Raw active minus control retention difference in `unit`; blank when only `paired_t` is available |
| `unit` | Native measurement unit of the retention outcome (`pairs`, `words`, `names`, `pictures`, `locations`, `occupations`, `points`, `percentage points`, `percent change` = (post - pre) / pre x 100, `percent of baseline` = post / pre x 100, or `unreported`) |
| `sd_active` | Active retention-change SD in `unit`; blank outside `paired_change_sd` / `parallel_change_sd` |
| `sd_control` | Control retention-change SD in `unit`; blank outside `paired_change_sd` / `parallel_change_sd` |
| `pre_sd_active` | Active pre-sleep SD in `unit` (`parallel_prepost_sd` only; blank otherwise) |
| `post_sd_active` | Active post-sleep SD in `unit` (`parallel_prepost_sd` only; blank otherwise) |
| `pre_sd_control` | Control pre-sleep SD in `unit` (`parallel_prepost_sd` only; blank otherwise) |
| `post_sd_control` | Control post-sleep SD in `unit` (`parallel_prepost_sd` only; blank otherwise) |
| `paired_t` | Signed paired t (or signed sqrt(F)); blank when not reported or inapplicable |
| `r_observed` | Empirical active-sham retention-change correlation (from IPD, paired t, or primary report); blank when unreported or parallel |
| `dispersion_assumed_sem` | `1` = unlabelled dispersion treated as SEM in primary, SD in sensitivity (Lustenberger 2016) |

## `data/crossover_raw_vs_change.csv`

7 acoustic crossover datasets with pre/post x active/sham IPD from Harlow et al. (2023; https://osf.io/8b49k/).

| Column | Meaning |
| --- | --- |
| `sample_id` | Sample ID (includes `ngo_2015_s2`, Study II active-control benchmark) |
| `study` | Study label |
| `n` | Complete-case crossover N |
| `r_within_sham` | Sham pre-post correlation |
| `r_within_active` | Active pre-post correlation |
| `r_pre_active_pre_sham` | Active pre vs. sham pre correlation |
| `r_post_active_post_sham` | Active post vs. sham post correlation |
| `r_pre_active_post_sham` | Active pre vs. sham post correlation |
| `r_post_active_pre_sham` | Active post vs. sham pre correlation |
| `r_change_active_sham` | Active overnight change vs. sham overnight change correlation |

## `data/eeg_contrasts.csv`

150 windowed EEG contrasts across 29 samples.

| Column | Meaning |
| --- | --- |
| `sample_id` | Sample ID matching `retention_tasks.csv` |
| `study` | Study label |
| `modality` | `electrical` or `acoustic` |
| `target` | `SO/SWA`, `Spindle`, or `Coupling` |
| `window` | `acute_evoked_or_ON`, `post_train_gap`, or `sustained_period_or_night` |
| `metric` | EEG measure / band / ROI |
| `n_active` | Analysed EEG N: crossover n for paired methods (`m`, `e`, `t`, `f`, `p`, `q`), or active-group n for independent-group methods (`im`, `it`) |
| `n_control` | Control-group EEG N for independent-group methods (`im`, `it`); blank (inapplicable) for paired crossover rows, which use `n_active` |
| `method` | `m` (paired mean/SD), `e` (paired mean/SEM), `t` (paired t), `f` (1-df F), `p` (paired p), `q` (diff/SE), `im` (indep mean/SD), `it` (indep t) |
| `value1`-`value4` | Numerical inputs for `method` (unused slots left blank): `m`/`e`/`im` = active mean, active SD/SEM, control mean, control SD/SEM; `t`/`f`/`p`/`it` = signed statistic in `value1`; `q` = mean diff in `value1`, paired SE in `value2` |
| `value5` | Optional descriptive paired t statistic where reported alongside `m`/`e` condition summaries (not used in the marginal-SD effect calculation; blank otherwise) |

## `data/brain_behaviour_correlations.csv`

77 study-reported EEG-memory correlations across 18 samples.

| Column | Meaning |
| --- | --- |
| `sample_id` | Sample ID matching `retention_tasks.csv` |
| `study` | Study label |
| `modality` | `electrical` or `acoustic` |
| `correlation_design` | `paired_difference` (active-sham EEG vs. active-sham memory) or `single_night` |
| `eeg_metric` | EEG measure |
| `memory_task` | Memory measure |
| `condition` | `Active - Sham`, `Active`, `Sham`, or active arm (`Active: SO`, `Active: SP`, `Active: SPd`) |
| `coefficient_type` | `Pearson`, `Spearman`, `unspecified`, or `imputed_null` |
| `n` | Analysed N |
| `r` | Correlation (or printed bound / 0 for qualitative null) |
| `r_relation` | `=`, `>`, or `<` |
| `analysis_tier` | `primary`, `boundary_sensitivity`, or `qualitative_null_zero_imputed` |
