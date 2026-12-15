# Results

Aggregate results behind the tables and figures of the paper and of its supporting information (S1 and S2 Appendices), as written by the scripts in `code/`. They are estimates, summaries over tracts or types of tracts, or summaries over thousands of devices. None of them holds data on individual devices or tract-level data derived from the licensed Advan data. The folders mirror the `Analysis/` folder that the scripts write to, and `code/setup_inputs.py` copies them there, where the figure scripts read them. Table and figure numbers are those of the revised manuscript.

Names used in the files: E, M, and N are enclave, mixed, and native tracts, and E2N is the type of the ordered pairs from an enclave to a native tract (and so on for the other types). psi_EN, psi_MN, and psi_EM are the log odds ratios of the types of tracts, delta_E2N and the other delta_ terms are the contrasts of the types of pairs with native-to-native pairs, and cyclic and n2e_minus_e2n are their asymmetries. In the gravity models, the specifications a to g are those of S2 Table G, with sg for SafeGraph and np for Neighborhood Patterns Plus.

## `diag/`: network regressions of the paper

The tobit network regressions of the paper and of the S1 Appendix, fitted with the latent variables of the tracts paired with themselves drawn at every iteration (`AME_DIAG=1`, `run_diag_refits.sh`).

| File | Contents |
|---|---|
| `draws_rev39.csv.gz` | Saved posterior draws (run, draw, parameter, value) of the regression and variance parameters and of the quantities computed from them (log odds ratios, contrasts, asymmetries), 900 per fit after the first 100 of each chain, for every fit except the jackknife replicates, from `diag_draws_rev39.py` |
| `jackknife_means_rev39.csv` | Posterior means of the 80 fits of the delete-one-cluster jackknife (spec, run, tracts kept, parameter, mean), from `diag_draws_rev39.py` |
| `summaries/posterior_summaries.csv` | Posterior means, standard deviations, 95% credible intervals, draws above zero, effective sample sizes, and Geweke statistics of every fit, and of the four chains of a model pooled (runs `pool_*`) (Tables 3 and 4, S1 Tables A to F), from `network_summaries.py` |
| `summaries/bayes_factors.csv` | Bayes factors of the one-sided hypotheses about the log odds ratios, contrasts, and asymmetries, with the categories of Kass and Raftery (Table 4, S1 Tables B to D and F) |
| `summaries/rhat.json`, `summaries/rhat_per_parameter.json` | Potential scale reduction factors over the four chains of the unadjusted, adjusted, and race-adjusted models and of the models with controls added one group at a time (S1 Tables C and D) |
| `summaries/jackknife.csv` | Delete-one-cluster jackknife of the adjusted (`full`) and race-adjusted (`full_race`) models: standard errors, 95% intervals, and ranges (S1 Table I, Fig 3) |
| `moran_rev39.json` | Moran's I of the posterior means of the sender and receiver effects of models 4 to 6, raw and within types of tracts, with permutation p-values (S1 Appendix, Spatial dependence), from `ame_moran.py` |
| `ame/posterior_summaries.csv`, `ame/posterior_draws.csv.gz`, `ame/run_info.txt` | Summaries and saved draws of models 1 to 6 written by `ame_models.R`, with software versions and run times |
| `ame/rev12/posterior_summaries_rev12.csv`, `gelman_rubin_rev12.csv`, `run_info_rev12.txt` | The same for the fits of `ame_models_rev12.R` |
| `sensitivity/review5/network_*` | Summaries of the fits of `review5_network.R` and `review5_network_more.R`: posterior summaries, R-hat, posterior predictive checks (`network_gof.csv`, S1 Table H), the jackknife and its replicates, and Moran's I of the tract effects |

The output files of `ame_models.R` name models 1 to 6 by their earlier labels: (1) Physical is the distance model, (2) Economic the commuting model, (3) Social the transit model, (4) Control the controls-only model, (5) Enclave the unadjusted model, and (6) Neighborhood the adjusted model. In `draws_rev39.csv.gz`, runs m1 to m6 are these models, m7 to m9 the unadjusted model with distance, commuting, and income added one at a time, m10 the race-adjusted model, m5rrl and m6rrl the unadjusted and adjusted models with the row-rank likelihood, and the other runs those listed in `review5_network.R` and `review5_network_more.R`.

## `ame/`: network regressions of version 1.0.0

Fits whose sampler kept the latent variables of the tracts paired with themselves at their starting values. They are kept for comparison. The revised paper uses `diag/`.

| File | Contents |
|---|---|
| `posterior_summaries_py.csv` | Posterior medians, 95% intervals, effective sample sizes, and Geweke statistics of the parameters of models 1 to 6, from `ame_from_rds.py` |
| `posterior_summaries_psi.csv`, `psi_summaries.json`, `psi_diagnostics.json` | Log odds ratios of the types of tracts and their diagnostics, from `psi_summaries.py` |
| `posterior_draws_py.csv.gz` | Saved posterior draws (model, draw, parameter, value) |
| `moran_tract_effects.json` | Spatial autocorrelation of the tract effects, from `ame_moran.py` |
| `inputs/table1_by_type.csv` | Means of the tract characteristics by type (Table 2), from `ame_inputs.py`. Current |
| `rev12/posterior_summaries_rev12.csv`, `gelman_rubin_rev12.csv`, `run_info_rev12.txt` | Fits of `ame_models_rev12.R` |

## `activity_spaces/`: individual activity spaces

Summaries of the activity spaces of 73,145 devices on a 250 m grid (S2 Appendix, Tables V and W, Figs A and G), written by `activity_spaces.py`, `activity_space_summaries.py`, `activity_space_tract_clustered.py`, `activity_space_floor.py`, and `home_cell_agreement.py`.

| File | Contents |
|---|---|
| `activity_space_curves_cpt60.csv` | Size of the level-γ activity spaces (cells) and exposure to the foreign-born over them, by type of home tract and level |
| `activity_space_size_all_cpt60.csv` | Size of the activity spaces of all devices, by level |
| `activity_space_size_model_cpt60.csv` | Log-linear model of the size of activity spaces: estimates and standard errors |
| `activity_space_size_rr_cpt60.csv`, `activity_space_size_rr_tract_cpt60.csv` | Rate ratios against native tracts by level, with standard errors clustered by device or by home tract |
| `activity_space_size_wald_cpt60.csv`, `activity_space_size_wald_tract_cpt60.csv` | Wald tests of the model terms |
| `exposure_change_by_level_cpt60.csv`, `exposure_change_by_level_tract_cpt60.csv` | Paired differences between the exposure in the core activity space and at other levels, by type of home tract |
| `home_agreement_cpt60.csv`, `home_cell_agreement_cpt60.csv` | How often the core activity space reaches the home tract |
| `home_overall_summary_cpt60.csv`, `home_overall_tract_cpt60.csv`, `home_vs_overall_cpt60.csv` | Devices, hours, sizes, and exposure in the core and full activity spaces, by type of home tract |
| `type_differences_cpt60.csv` | Differences between types of home tract |
| `activity_space_floor_cpt60.json` | Checks: the number of cells beyond the first, single-cell activity spaces, devices whose core reaches the home tract |
| `interval_histogram.csv` | Intervals between consecutive pings, by whether the two pings are in the same tract (S2 Fig A) |
| `time_by_gap_threshold.csv` | Assigned time and devices under each gap threshold |
| `ping_filter_counts.csv` | Pings read and pings dropped by each filter |

## `exposure/`: exposure and isolation

| File | Contents |
|---|---|
| `exposure_summary.json` | County isolation, exposure and gaps for each measure, means by type and income quartile, co-national isolation, time away from home by type of destination (Table 5, Figs 4 to 7, S2 Tables S and U), from `exposure_measures.py` |
| `table_time_away_by_destination_type.csv` | Share of time away from home spent in each type of tract, by type of home tract |

## `sensitivity/`: checks of the first submission

| File | Contents |
|---|---|
| `robustness_rev8.json` | Benchmarks and departures (S2 Tables K to M), deciles (S2 Table P), draws from the ACS margins of error (S2 Table F), joint models of nativity and race, from `robustness_rev8.py` |
| `ppml_gravity_rev8.csv` | Gravity models of both mobility sources, from `robustness_rev8.py` (S2 Table G uses the version in `review5/table_a_rev34.csv`) |
| `ppml_gravity.csv` | Earlier gravity models of both sources, from `robustness_tract.py` |
| `robustness_tract.json` | Gravity and inverse-distance benchmarks, a common share of time at home (S2 Table D), agreement between the sources, co-national isolation (S2 Table U, Fig E) |
| `robustness_rev9.json` | Distance bands (S2 Table O), gravity models for pairs within 15 km and for subtypes of enclave tracts (S2 Table I), censored pairs (S1 Table G), out-degree regression |
| `bootstrap_exposure_cpt60.csv`, `bootstrap_refit_cpt60.csv` | Bootstrap over devices, with the benchmarks refitted in every replicate (S2 Table E) |
| `exposure_variants_cpt.csv`, `exposure_by_gap_threshold.csv` | Measures under other gap thresholds, minimum hours, and the pooled estimator (S2 Table C) |
| `activity_space_robustness_cpt60.csv` | Rate ratios of the size of activity spaces under other specifications (S2 Table W) |
| `further_analyses/out_counterfactual.json` | Margin-preserving benchmark (Table 5, S2 Table N), from `p2_counterfactual.py` |
| `further_analyses/out_distance.json` | Other measures of distance (S2 Table J), from `p2_distance.py` |
| `further_analyses/out_advan.json` | Departures from geography in both sources (S2 Table Q), from `p2_advan.py` |
| `further_analyses/out_pn.json` | Other allocations of the time between pings and periods of the day and week (S2 Tables B and T), from `p2_pn.py` |
| `further_analyses/out_acs_error.json` | Residential gap corrected for the sampling error of the ACS (S2 Appendix), from `p2_acs_error.py` |
| `further_analyses/out_spatial_boot_K40.json`, `out_periods_boot.json`, `out_race_boot.json` | Earlier spatial block bootstraps in Python and the joint models of nativity and race, from `p2_spatial_bootstrap.py`, `p2_periods_boot.py`, and `p2_race_boot.py`. The revised paper uses `review5/` |

## `sensitivity/review5/`: gravity models, spatial bootstrap, and other checks of the revision

| File | Contents |
|---|---|
| `inputs/tracts_review5.csv` | One row per tract: type, population, foreign-born residents and share, income, density, land area, transit service, jobs, out-degree, devices, income quartile, internal point, 2010 center of population, Eastside and interior flags, share of non-Hispanic White residents, and the clusters of the spatial block bootstrap (k20, k40, k80), from `review5_prep.py` |
| `inputs/dyads_review5.csv.gz` | One row per ordered pair of different tracts: distances between internal points and between centers of population, Lake Washington crossing, Vashon ferry, commuters, racial and ethnic dissimilarity, and absolute differences in log income, log density, and foreign-born share |
| `inputs/prep_info.json` | Counts and cluster sizes |
| `tract_full.csv` | Statistics of the gravity models and benchmarks on the full data, with the published values, from `review5_tract.R` |
| `tract_boot_K20.csv`, `tract_boot_K40.csv`, `tract_boot_K80.csv` | Their replicates in the spatial block bootstrap with 20, 40, and 80 clusters (one row per replicate) |
| `tract_summary.csv` | Estimates, bootstrap standard errors, and 95% percentile intervals (S2 Table H, Figs 3 and 4) |
| `tract_run_info.txt` | Software versions and settings |
| `table_a_rev34.csv` | Gravity models of both sources, specifications a to g, with dyad-robust 95% confidence intervals (S2 Table G, Fig 3), from `review5_table_a.py` |
| `newbench.json` | Gravity benchmarks with commuting, with racial and ethnic dissimilarity, with both, and with a decline with distance by density tercile (S2 Table K), from `review5_benchmarks.py` |
| `periods_boot_K40.json` | Spatial block bootstrap of the measures by period of the day and week (S2 Table T), from `review5_periods_boot.py` |
| `tobit_fe_summary.json`, `tobit_fe_jk.json` | Tobit model with fixed effects for origin and destination tracts and its delete-one-cluster jackknife (S1 Table I), from `review5_tobit_fe.py` |
| `glmm_summary.csv`, `glmm_run_info.txt` | Tweedie mixed models (S1 Table K), from `review5_glmm.R` |
| `diag_refit_summary.csv`, `diag_refit_rhat.csv`, `diag_refit_info.txt` | Test of the draw of the latent variables of the tracts paired with themselves (S1 Appendix), from `review5_diag_refit.R` |
| `typ_rerun_summary.csv`, `typ_rerun_rhat.csv`, `typ_rerun_blocks.csv`, `typ_rerun_info.txt` | The model with the tract types as row and column covariates before that draw (S1 Appendix), from `review5_typ_rerun.R` |
| `home_validation_by_tract.csv` | For each tract: devices, devices observed at night, devices whose night-time tract is their estimated home, and out-degrees over all hours and daytime hours for all devices, corroborated homes, and night-time homes (S2 Table A), from `review5_devices.py` |
| `device_checks_homes.json`, `device_checks_tableG.json` | The same agreement by type of tract, and device counts under other gap thresholds and minimum hours (S2 Tables A and C) |

## `sensitivity/review7/`: other analyses of the revision

From the R scripts in `code/review7/`. Files `*_reps_K20.csv`, `*_reps_K40.csv`, and `*_reps_K80.csv` hold the replicates of the spatial block bootstrap with 20, 40, and 80 clusters (one row per replicate), and the `*_summary.csv` files the estimates and intervals.

| File | Contents |
|---|---|
| `coverage_summary.csv` | Device coverage and the foreign-born share, with heteroskedasticity-robust and spatial-bootstrap intervals (S2 Appendix, Pings, devices, and coverage) |
| `homes_summary.csv`, `homes_reps_K*.csv` | The main measures with all devices, with corroborated homes, and with night-time homes, with dyad-robust and spatial-bootstrap intervals (S2 Table A) |
| `types_deciles_summary.csv`, `types_deciles_reps_K*.csv` | Gravity models with the deciles of the foreign-born share as types (S2 Table P) |
| `types_redraws.csv`, `types_redraws_summary.csv` | Tract types redrawn from the ACS margins of error, with the gravity models refitted in each of 1,000 draws (S2 Table F) |
| `roads_summary.csv`, `roads_reps_K*.csv`, `roads_distance_info.txt` | The main comparisons with road distances (S2 Tables H and J). They contain information from OpenStreetMap |
| `periods_summary.csv`, `periods_reps_K40.csv`, `periods_combine_info.txt` | Periods of the day and week with and without the weeks of Thanksgiving and from Christmas to New Year (S2 Table T) |
| `conational_corrected.csv` | Co-national isolation corrected for the sampling error of the ACS (S2 Table U) |
| `scale_summary.csv`, `scale_units.csv` | County gaps with larger spatial units, and the unit of each tract in each partition (S2 Table R) |
| `activity_homes_summary.csv` | Sizes of individual activity spaces and exposure outside the core for all devices, devices whose homes agree with their night-time tracts, and devices observed at night (S2 Table W) |
| `network_rrl_summary.csv` | Race-adjusted model with the row-rank likelihood (S1 Table E) |
| `car_summary.csv` | Network regressions with a conditional autoregressive prior for the tract effects (S1 Table J) |

## `data_quality/`

| File | Contents |
|---|---|
| `pings_by_local_time.csv` | Pings in King County from the devices with a home in the county, in each 10-minute interval of each day (S2 Fig B), from `ping_times.py` |

## `ties/`: ties to countries of origin

| File | Contents |
|---|---|
| `sci_enclave_tests.json` | Rank correlations, panel regression, and comparisons of tract types for the Social Connectedness Index (S2 Fig F), from `sci_by_tract.py` |
| `sci_twoway_se.json` | Standard errors of the panel regression clustered by tract, country, ZIP code area, and two-way, from `sci_twoway_se.py` |
