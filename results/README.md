# Results

Aggregate results behind the tables and figures of the paper and of its supporting information (S1 and S2 Appendices), as written by the scripts in `code/`. They are estimates, summaries over tracts, or summaries over thousands of devices. None of them holds data on individual devices or tract-level data derived from the licensed Advan data. The folders mirror the `Analysis/` folder that the scripts write to, and `code/setup_inputs.py` copies them there, where the figure scripts read them.

## `activity_spaces/`: individual activity spaces

Summaries of the activity spaces of 73,145 devices on a 250 m grid (Table 5, Fig 9, S2 Appendix Table H), written by `activity_spaces.py`, `activity_space_summaries.py`, `activity_space_tract_clustered.py`, `activity_space_floor.py`, and `home_cell_agreement.py`.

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

## `ame/`: network regressions

| File | Contents |
|---|---|
| `posterior_summaries_py.csv` | Posterior medians, 95% intervals, effective sample sizes and Geweke statistics of the parameters of models 1 to 6 (Table 3, Fig 4), from `ame_from_rds.py` |
| `posterior_summaries_psi.csv`, `psi_summaries.json`, `psi_diagnostics.json` | Log odds ratios of the types of tract pairs and their diagnostics (Tables 3 and 6, S1 Appendix), from `psi_summaries.py` |
| `posterior_draws_py.csv.gz` | Saved posterior draws (model, draw, parameter, value), for the trace plots of the S1 Appendix |
| `moran_tract_effects.json` | Spatial autocorrelation of the tract effects (S1 Appendix), from `ame_moran.py` |
| `inputs/table1_by_type.csv` | Means of the tract characteristics by type (Table 2), from `ame_inputs.py` |
| `rev12/posterior_summaries_rev12.csv` | Stepwise models, the model with racial and ethnic dissimilarity, the extra chains, and the rank-likelihood models (S1 Appendix, Tables C to E), from `ame_models_rev12.R` |
| `rev12/gelman_rubin_rev12.csv` | Potential scale reduction factors of models 5 and 6 over four chains (S1 Appendix, Table C) |
| `rev12/run_info_rev12.txt` | Software versions and run times |

## `exposure/`: exposure and isolation

| File | Contents |
|---|---|
| `exposure_summary.json` | County isolation, exposure and gaps for each measure, means by type and income quartile, co-national isolation, time away from home by type of destination (Table 4, Figs 5 to 8), from `exposure_measures.py` |
| `table_time_away_by_destination_type.csv` | Share of time away from home spent in each type of tract, by type of home tract |

## `sensitivity/`: checks (S2 Appendix)

| File | Contents |
|---|---|
| `ppml_gravity_rev8.csv` | Gravity models of both mobility sources (Table A), from `robustness_rev8.py` |
| `ppml_gravity.csv` | Earlier gravity models of both sources, from `robustness_tract.py` |
| `robustness_rev8.json` | Benchmarks and departures (Tables B to D), deciles (Table J), draws from the ACS margins of error (Table K), joint models of nativity and race |
| `robustness_tract.json` | Gravity and inverse-distance benchmarks, a common share of time at home (Table E), agreement between the sources, co-national isolation (Table I, Fig 10) |
| `robustness_rev9.json` | Distance bands (Table L), gravity models for pairs within 15 km and for subtypes of enclave tracts (Table M), censored pairs (Table N), out-degree regression |
| `bootstrap_exposure_cpt60.csv`, `bootstrap_refit_cpt60.csv` | Bootstrap over devices, with the benchmarks refitted in every replicate (Table F) |
| `exposure_variants_cpt.csv`, `exposure_by_gap_threshold.csv` | Measures under other gap thresholds, minimum hours, and the pooled estimator (Table G) |
| `activity_space_robustness_cpt60.csv` | Rate ratios of the size of activity spaces under other specifications (Table H) |
| `further_analyses/out_counterfactual.json` | Margin-preserving benchmark (Table P), from `p2_counterfactual.py` |
| `further_analyses/out_spatial_boot_K40.json` | Spatial block bootstrap, 40 clusters and 200 replicates (Table Q), from `p2_spatial_bootstrap.py` |
| `further_analyses/out_distance.json` | Other measures of distance (Table R), from `p2_distance.py` |
| `further_analyses/out_advan.json` | Departures from geography in both sources (Table S), from `p2_advan.py` |
| `further_analyses/out_pn.json` | Other allocations of the time between pings and periods of the day and week (Tables T and U), from `p2_pn.py` |
| `further_analyses/out_periods_boot.json` | Spatial block bootstrap for the periods (Table U), from `p2_periods_boot.py` |
| `further_analyses/out_race_boot.json` | Nativity and racial and ethnic composition estimated jointly, with spatial-bootstrap intervals, from `p2_race_boot.py` |
| `further_analyses/out_acs_error.json` | Residential gap corrected for the sampling error of the ACS, from `p2_acs_error.py` |

## `data_quality/`

| File | Contents |
|---|---|
| `pings_by_local_time.csv` | Pings in King County from the devices with a home in the county, in each 10-minute interval of each day (S2 Fig B), from `ping_times.py` |

## `ties/`: ties to countries of origin

| File | Contents |
|---|---|
| `sci_enclave_tests.json` | Rank correlations, panel regression, and comparisons of tract types for the Social Connectedness Index (Fig 12), from `sci_by_tract.py` |
| `sci_twoway_se.json` | Standard errors of the panel regression clustered by tract, country, ZIP code area, and two-way, from `sci_twoway_se.py` |
