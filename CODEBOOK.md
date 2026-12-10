# Codebook

Variable definitions for the prepared datasets in `data/` and the generated tables in `outputs/`.

## Prepared data (`data/`)

### `data/probabilistic_cuing.csv` and `data/mental_fatigue.csv`

Each row is one primary experiment from Giménez-Fernández et al. (2021; biased training phase, *k* = 42) or Holgado et al. (2023; physical performance outcomes, *k* = 46).

| Variable | Type | Description |
| :--- | :--- | :--- |
| `study` | character | Experiment identifier from the published meta-analysis archive. |
| `n` | integer | Sample size (number of participants in the within-participant contrast). |
| `yi` | numeric | Standardised mean difference standardised by difference scores (*d*z). |
| `vi` | numeric | Conventional sampling variance, 1/*n* + *d*z²/(2*n*). |
| `sei` | numeric | Conventional standard error, √`vi`. |
| `design` | character | Design classification (`change_score` for all rows). |
| `design_precision` | numeric | Modified standard error, 1/√*n*. |

### `data/metalab_literatures.csv`

One row per MetaLab standardised-mean-difference literature (*m* = 28; main-text summary counts restrict to the 27 literatures with *k* ≥ 10).

| Variable | Type | Description |
| :--- | :--- | :--- |
| `dataset` | character | MetaLab literature identifier matching `metalab_effects.csv`. |
| `label` | character | Display name used in tables and figures. |
| `effect_direction` | character | Expected effect direction (`positive` or `negative`) used by conditional PET-PEESE and RoBMA. |
| `k` | integer | Number of analysed effects after removing mathematically impossible rows. |
| `paired_effects` | integer | Number of paired effects standardised by raw scores with an archived within-person correlation. |
| `r_pooled` | numeric | Unweighted arithmetic mean of the archived within-person correlations across `paired_effects` in the literature (`NA` when `paired_effects` = 0). |

### `data/metalab_effects.csv`

One row per analysed effect size across the 28 MetaLab literatures (2,664 rows total).

| Variable | Type | Description |
| :--- | :--- | :--- |
| `dataset` | character | MetaLab literature identifier matching `metalab_literatures.csv`. |
| `paper` | character | Paper/study identifier used to cluster effects in the multilevel and cluster-robust Egger tests. |
| `row` | integer | Original `unique_row` index in the MetaLab CSV file. |
| `yi` | numeric | Hedges' *g* as analysed. |
| `vi` | numeric | Conventional sampling variance of `yi`. |
| `sei` | numeric | Conventional standard error, √`vi`. |
| `n` | integer | Primary sample size (`n_1` in MetaLab). |
| `n2` | integer | Second-group sample size for independent-groups studies (`NA` for within-participant studies). |
| `participant_design` | character | Participant design in the source study: `within_one` (one sample), `within_two` (two conditions on the same participants), or `between` (independent groups). |
| `design` | character | Precision formula used in the analysis: `one_sample`, `paired_marginal`, `paired_no_r` (paired with no available correlation, precision √(2/*n*)), `two_group`, or `supplied_variance` (precision from the absolute ratio of *d* to *t*). |
| `correlation_source` | character | Origin of the correlation used for a paired raw-score effect: reported, reconstructed from study statistics, or imputed by the archive. Missing for other precision formulas. |
| `r_archived` | numeric | Archived within-person correlation for `paired_marginal` rows (`NA` otherwise). |
| `design_precision_study_r` | numeric | Precision predictor using the archived correlation for each paired row; used to compute unexplained SE variance (1 − *R*²) and Supplement Table S5. |
| `design_precision` | numeric | Primary modified standard error, evaluating paired raw-score effects at the literature-wide `r_pooled` from `metalab_literatures.csv`. |

### `data/metalab_removed_rows.csv`

The 16 mathematically impossible MetaLab rows removed prior to analysis (Supplement Table S7).

| Variable | Type | Description |
| :--- | :--- | :--- |
| `dataset` | character | MetaLab literature identifier. |
| `label` | character | Display name of the literature. |
| `row` | integer | Original `unique_row` index in the MetaLab CSV file. |
| `study` | character | Archived short citation from MetaLab. |
| `n` | integer | Recorded sample size. |
| `g` | numeric | Archived Hedges' *g*. |
| `vi` | numeric | Archived sampling variance. |
| `mean_1` | numeric | Recorded sample mean. |
| `chance` | numeric | Recorded chance baseline. |
| `sd_1` | numeric | Recorded sample standard deviation. |
| `reason` | character | Mathematical contradiction identifying why the recorded values cannot co-occur. |

## Simulation outputs (`outputs/simulation/`)

### `study1_grid.csv` and `study1_summary.csv`

Monte Carlo simulation grid (252 conditions) and aggregated estimator performance.

| Variable | Type | Description |
| :--- | :--- | :--- |
| `id` | integer | Condition index (1–252); simulation seed is `20261115 + id`. |
| `item` | character | Simulation experiment: `effect`, `effect_k`, `spread`, `size`, `paired_r`, `paired_r_fixed_n`, or `heterogeneity`. |
| `design` | character | Study design: `Two groups`, `One sample`, or `Paired`. |
| `x` | numeric | Value of the varied parameter plotted on the horizontal axis. |
| `mu`, `tau` | numeric | True mean effect and between-study standard deviation. |
| `n_min`, `n_max` | integer | Lower and upper bounds of the uniform per-study sample-size distribution (per group in `Two groups`). |
| `retain` | numeric | Publication probability for nonsignificant studies (one-sided *p* ≥ .05): `1` (none), `0.5` (moderate), or `0.1` (strong). |
| `rho` | numeric | Population within-person correlation for paired designs. |
| `k` | integer | Number of studies per simulated literature (20, 40, or 80). |
| `reps` | integer | Number of simulated literatures per condition (1,000). |
| `method` | character | Estimator or summary: `Random effects`, `Trim-and-fill`, `Egger`, `PET`, `PEESE`, `PET-PEESE`, `Coupling index`, or `Mean g`. |
| `precision` | character | Precision specification: `conventional`, `design`, `study_r` (paired with each study's sample *r*), `n_only` (paired 1/√*n*), `transformed` (variance-stabilised asinh), or `none`. |
| `ok`, `failures` | integer | Number of converged and failed fits across `reps`. |
| `mean`, `median` | numeric | Mean and median estimate across converged fits. |
| `bias`, `mcse`, `sd`, `rmse` | numeric | Bias relative to `mu`, Monte Carlo SE of the mean, standard deviation, and root mean square error. |
| `coverage` | numeric | Proportion of 95% intervals containing `mu` (`NA` for `Coupling index` and `Mean g`). |
| `reject` | numeric | Egger two-sided rejection rate at α = .05 (for `Egger`) or PEESE selection rate (for `PET-PEESE`). |

### `study1_limits.csv`

Large-sample reference values plotted as open circles in the simulation figures. Columns `id`, `item`, `design`, `x`, `mu`, `k`, `precision` match `study1_summary.csv`; `quantity` is `PET`, `PEESE`, or `coupling`; `value` is the analytical or quadrature limit; `source` indicates `large-k quadrature` or `paired fixed-n large-n limit`.

### `robma_summary.csv`, `robma_bridge_summary.csv`, and `robma_variants_summary.csv`

Aggregated Study 1 RoBMA simulation summaries (Figure 5, Table S2, and Table S3).

| Variable | Type | Description |
| :--- | :--- | :--- |
| `mu_true`, `retain` | numeric | True mean effect and nonsignificant publication probability. |
| `precision` / `variant` | character | Precision or SE specification: `conventional`, `design` (1/√*n* in PET/PEESE), `meanvar` (pooled-effect variance), `nullse` (1/√*n* throughout), or `vst` (variance-stabilised effects). |
| `reps` / `literatures` | integer | Number of simulated one-sample literatures summarised per row. |
| `mean_estimate` / `estimate` | numeric | Mean model-averaged effect estimate across literatures. |
| `mean_P_PET_PEESE` / `P_PET_PEESE` | numeric | Mean combined posterior probability on the PET and PEESE components. |
| `mean_P_selection` / `P_selection` | numeric | Mean posterior probability on the selection models. |
| `mean_P_none` / `P_none` | numeric | Mean posterior probability on the no-adjustment models. |
| `share_BF_bias_over_3` / `bias_BF_over_3_*` | numeric | Proportion of literatures with publication-bias Bayes factor > 3. |
| `convergence_warnings` / `ensemble_flagged` | numeric | Proportion of fits exceeding any convergence threshold (*R̂* > 1.01, bulk ESS < 400, or chain family occupancy range > .10). |

### Supporting check tables in `outputs/simulation/`

- `table1_benchmark.csv` — benchmark Study 1 values reported in Table 1.
- `tableS1_paired_limits.csv` — simulated fixed-*n* paired PET/PEESE estimates against closed-form limits (Table S1).
- `variance_share_check.csv` — accuracy of *t*²/(*t*² + 2*N*) with and without Hedges' *J* across 50,000 simulated studies per cell.
- `trimfill_check.csv` — proportion and direction of trim-and-fill imputations across 300 unbiased one-sample literatures at μ = 0.8.
- `robma_nonsignificant_before_selection.csv` — exact share of generated one-sample studies that are nonsignificant (one-sided *p* ≥ .05) before selection in the RoBMA simulation, by true mean effect (13% at μ = 0.8).
- `paired_independent_r_check.csv` — participant-level check at *n* = 100, ρ = .8, δ = 0.4 comparing same-sample *r*, independent-sample *r*, and population standardiser.

## Study 2 reanalysis outputs (`outputs/reanalysis/`)

- `study2_robma_saved.csv` — saved RoBMA MCMC summaries for all 30 empirical datasets under `conventional` and `design` precision (`mu_mean`, `mu_lower`, `mu_upper`, `mu_conditional_*`, `BF10_effect`, `BF_bias`, `P_no_adjustment`, `P_selection`, `P_PET`, `P_PEESE`, `max_rhat`, `min_ess`, `convergence_warning`).
- `study2_cases.csv` — all values reported in Table 2 for Probabilistic cuing and Mental fatigue.
- `study2_empirical_vst.csv` — conventional, modified-SE, and variance-stabilised (`transformed`) frequentist estimates for Mutual exclusivity, Probabilistic cuing, and Mental fatigue.
- `metalab_literatures.csv` — literature-level estimates across all 28 MetaLab literatures (Supplement Table S4), ordered by `unexplained_se_var` (1 − *R*²).
- `metalab_counts.csv` — threshold counts reported in Table 3 across all 27 literatures (*k* ≥ 10), literatures with an unadjusted mean ≥ 0.5, and literatures with unexplained SE variance > .33.
- `metalab_paired_comparison.csv` — study-specific *r* versus pooled *r* regression comparisons across the 17 paired MetaLab literatures (Supplement Table S5).
- `metalab_egger_dependence.csv` — counts of significant Egger tests across the 27 MetaLab literatures (*k* ≥ 10) under independent, multilevel, and cluster-robust models (Supplement Table S6).

### Reading the output variables

**Simulation checks.** In the benchmark table, `selection` identifies the publication condition. `unadjusted`, `pet_*` and `peese_*` are mean effect estimates, and `egger_pct_*` is the percentage of simulated literatures with a significant slope. The suffix gives the precision predictor. In the paired limits table, `pet_simulated` and `peese_simulated` are mean intercepts, and `pet_limit` and `peese_limit` are their theoretical limits at each population correlation `rho`.

In the variance-share check, `n_range` gives the study sample-size range and `mean_share` is the average fraction of conventional variance attributable to the squared effect. The error columns compare this fraction with its test-statistic approximation. `raw` and `J` identify the unadjusted and Hedges-corrected approximations. The prefixes `mean_abs_err`, `max_abs_err` and `q99_abs_err` give the mean, maximum and 99th percentile of absolute error.

In the trim-and-fill check, `literatures` is the number simulated. `mean_random_effects` and `mean_trim_and_fill` are mean effect estimates. `share_with_imputed_studies` is the fraction of literatures receiving any imputation, `mean_imputed` counts imputations per literature, and `share_imputed_on_low_side` is the proportion of literatures with imputations in which studies were added on the lower-effect side.

In the independent-correlation check, `delta` is the population mean difference in raw-score SD units, `reps` the number of simulated studies and `seed` the random seed. `pet_intercept_same` uses the same sample for the standardiser and correlation, `pet_intercept_independent_r` uses a second sample to estimate the correlation, and `pet_intercept_population_standardiser` uses the known population SD. Each `_mcse` is the HC0 Monte Carlo standard error of the corresponding intercept. `pet_intercept_asymptotic` is the same-sample limit, δ/(1 + ρ).

**Bayesian summaries.** `mu_mean`, `mu_lower` and `mu_upper` are the posterior mean and central 95% interval for the model-averaged effect. `mu_conditional_*` uses draws from models with an effect, and `mean_conditional` averages those conditional means across literatures. `BF10_effect` and `BF_bias` are inclusion Bayes factors for an effect and publication bias. `P_no_adjustment`, `P_selection`, `P_PET` and `P_PEESE` are posterior model-family probabilities. `max_rhat` and `min_ess` are the highest split rank-normalised R̂ and lowest bulk effective sample size over monitored parameters. `convergence_warning` is the fit-level flag summarised by `convergence_warnings`.

For simulated ensembles, `bias` is the mean estimate minus the true effect, `rmse` the root mean square error, and `coverage` the fraction of model-averaged 95% intervals containing the true effect. `median_BF_bias` and `median_BF10_effect` are medians across literatures. `share_BF_bias_over_10` and `share_BF10_over_3` are the fractions above the indicated thresholds. In the bridge comparison, `_bridge` identifies separately fitted component models and `_ensemble` the product-space sampler. `estimate_*` gives the mean effect, `P_PET_PEESE_*` and `P_selection_*` the mean posterior probabilities, and `median_bias_BF_bridge` the median inclusion Bayes factor. `agree_on_BF_over_3` is the fraction of matched literatures for which both methods give the same decision at that threshold.

**Empirical summaries.** For the adult cases and MetaLab datasets, `papers` counts distinct paper identifiers. `unexplained_se_var` is 1 − *R*² from regressing log conventional SE on log modified standard error (using the archived effect-specific correlation for paired rows). `unadjusted` gives the REML random-effects mean and `trim_and_fill` the adjusted estimate. `pet`, `peese` and `petpeese` identify fitted intercepts or the estimate chosen by conditional PET-PEESE. `egger_p` is the two-sided slope test. `robma_mu` and `robma_bf_bias` are the model-averaged mean and publication bias Bayes factor. Suffixes identify the conventional predictor, the primary design predictor, or the predictor using each effect's archived correlation (`study_r`). `lower` and `upper` identify 95% interval endpoints, frequentist confidence intervals for regressions and posterior credible intervals for RoBMA.

In the variance-stabilised empirical check, `estimator` and `precision` identify the method and predictor. `estimate`, `lower` and `upper` are on the original effect scale. `slope_p` is the two-sided slope test where applicable and `selected` identifies the regression chosen by conditional PET-PEESE. In the count tables, `subset` identifies the inclusion rule and `literatures` its denominator. `egger_sig_*` counts two-sided slope tests below .05, `opposite_sign_pet_*` counts PET intercepts opposite the unadjusted mean, and `robma_bf_over_3_*` counts bias Bayes factors above 3. In the dependence table, `independent`, `multilevel` and `cluster_robust` are the corresponding significant Egger counts for independent effects, effects nested within papers and paper-clustered standard errors.
