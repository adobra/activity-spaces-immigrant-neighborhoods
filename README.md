# Beyond the immigrant enclave: data and code

Data and code for

> Marquez N, Curran S, Dobra A. Beyond the immigrant enclave: Activity space segregation between immigrant and native neighborhoods. Submitted to *PLOS ONE*.

The study estimates where the residents of each census tract of King County, Washington, spend their time, from the mobile phone locations of 75,314 residents (SafeGraph, November 2018 to January 2019). It compares immigrant enclave tracts and native tracts with network regressions, gravity models, and mobility-based exposure measures.

This is version 1.1.0, which accompanies the revised manuscript. [`CHANGELOG.md`](CHANGELOG.md) lists the changes from version 1.0.0. The numbers of tables and figures below are those of the revised manuscript and of its S1 and S2 Appendices. Comments inside the scripts sometimes give the numbers of earlier drafts.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219197.svg)](https://doi.org/10.5281/zenodo.25219197)

## Contents

| Folder | Contents |
|---|---|
| [`data/`](data/README.md) | Relational strengths between the 397 populated 2010 census tracts of King County (overall, by period of the day and week, and under other allocations of time), tract-level measures and covariates, tract-pair covariates, and the American Community Survey (ACS) tables used. Unchanged from version 1.0.0 |
| [`results/`](results/README.md) | Aggregate results behind the tables and figures: posterior draws and summaries of the network regressions, bootstrap replicates and intervals, robustness checks, and summaries of the individual activity spaces |
| `code/` | The Python and R scripts of the analysis (listed below). The analyses added in the revision are in `code/review5/` and `code/review7/` (named after our internal rounds of review), and the figure scripts are in `code/figures/` |

## Data that are not included

**SafeGraph location data.** Our data access agreement does not allow us to share the pings or the estimated home locations of the devices. Other researchers can obtain these data only from SafeGraph Inc. The repository holds no data on individual devices. Each row of relational strengths averages the devices of one home tract (at least 34 devices, or at least 20 for a period of the day and week). The other files derived from these data hold counts or averages over tracts, types of tracts, or all devices, or estimates of models fitted to the relational strengths.

**Fits of the network regressions.** The saved fits hold fitted values for every pair of tracts, so they stay with the location data. `results/diag/` holds the posterior draws of the regression and variance parameters and of the quantities computed from them.

**Advan Neighborhood Patterns Plus.** The second mobility source is licensed, and we cannot redistribute it or tract-level data derived from it. Other researchers can obtain it from Dewey Data (Advan Research, Foot Traffic / Neighborhood Patterns Plus, <https://doi.org/10.82551/HYH5-PC45>). `code/prepare_dewey_data.R` prepares it for the analysis. The results hold only model estimates and county-level summaries from this source.

**Road distances.** `code/review7/review7_roads.R` computes the road distances between tracts from the OpenStreetMap extract of Washington of 1 January 2019, `washington-190101.osm.pbf` (Geofabrik, <https://download.geofabrik.de/north-america/us/washington.html>), placed in the project's `Data/osm/` folder or at the path in the environment variable `R7_OSM`. The distances form a database derived from OpenStreetMap, which is under the Open Database License, so we do not include them. The results computed with them (`results/sensitivity/review7/roads_*`) contain information from OpenStreetMap (© OpenStreetMap contributors).

**Social Connectedness Index.** Meta's index is public (<https://data.humdata.org/dataset/social-connectedness-index>). `code/sci_by_tract.py` puts it on the tracts, and `results/ties/` holds the test statistics.

**Other public data.** `code/download_data.R` downloads the TIGER/Line tracts, the LODES commuting flows, the EPA Smart Location Database, and the ACS tables (it needs a free Census API key in `~/.Renviron`). The ACS tables that the analysis uses are in `data/acs/`. Three Census files are downloaded by hand into the project's `Data/` folder: the cartographic boundary file of Washington's tracts, `cb_2019_53_tract_500k` (unzipped, for the maps), King County's area water, `tl_2019_53033_areawater` (unzipped, for `p2_distance.py` and `review5_prep.py`), and the 2010 centers of population of the tracts, `CenPop2010_Mean_TR.txt`, in `Data/cenpop/` (for `review5_prep.py`).

## Reproducing the results

The scripts read a project folder (`PROJECT_DIR`, with `Data/` for public inputs and `Analysis/` for results) and a folder of aggregates derived from the location data (`SAFEGRAPH_DIR`). `code/setup_inputs.py` fills both with the data and results of this repository, so that the analyses of tracts and tract pairs can be rerun without the location data. It does not overwrite existing files unless it is given `--force`. The commands below run from the repository folder.

```bash
python3 code/setup_inputs.py . work/project work/safegraph
export PROJECT_DIR=$PWD/work/project SAFEGRAPH_DIR=$PWD/work/safegraph
Rscript code/download_data.R --dest=$PROJECT_DIR/Data      # public data not in the repository
mkdir -p out
```

Some examples:

```bash
# Network regressions of the paper: 135 tobit fits that draw the latent variables of the tracts paired with themselves
# at every iteration (about 6 to 8 hours with 18 fits at a time), then their posterior draws and summaries
bash code/run_diag_refits.sh 18
python3 code/diag_draws_rev39.py
python3 code/network_summaries.py                  # Tables 3 and 4, S1 Tables A to F and I
python3 code/ame_moran.py $SAFEGRAPH_DIR/derived/diag/ame/fits $PROJECT_DIR out/moran.json

# Gravity models (PPML) of the relational strengths
python3 code/ppml_gravity.py $SAFEGRAPH_DIR/derived/ame/theta_397.csv $PROJECT_DIR/Analysis/ame/inputs out/ppml_gravity.csv

# Exposure measures ("none" skips the comparison with the licensed second source)
python3 code/exposure_measures.py $PROJECT_DIR/Data $SAFEGRAPH_DIR/derived/safegraph_pings/theta_cpt60.npz none out/exposure

# Analyses of the revision that need only the shared and public data (outputs in $PROJECT_DIR/Analysis/sensitivity/review7)
Rscript code/review7/review7_scale.R run
Rscript code/review7/review7_conational.R run
Rscript code/review7/review7_types.R run 1000 8      # 1,000 replicates, 8 R processes
Rscript code/review7/review7_car.R check

# Figures
python3 code/figures/figs_rev40.py $PROJECT_DIR $PROJECT_DIR/Analysis/sensitivity/further_analyses out/figures \
    $PROJECT_DIR/Analysis/sensitivity/review5/table_a_rev34.csv $PROJECT_DIR/Analysis/diag/summaries/jackknife.csv
python3 code/figures/fig_trace_plots.py $PROJECT_DIR out/figures
python3 code/figures/fig_sources_rev32.py $PROJECT_DIR/Analysis/exposure/tract_exposure_measures.csv \
    $PROJECT_DIR/Analysis/sensitivity/benchmarks_by_tract_rev8.csv out/figures
python3 code/fig_conational_rev11.py results/sensitivity/robustness_tract.json out/figures
```

From the shared data, `exposure_measures.py` reproduces the tract measures of `data/tracts.csv` and the county summaries in `results/exposure/exposure_summary.json` exactly, and `ppml_gravity.py` and `p2_pn.py` reproduce the published estimates to within rounding error. `network_summaries.py` reproduces the summaries in `results/diag/summaries/` exactly from `results/diag/draws_rev39.csv.gz`, and the figure scripts redraw the figures of the paper, except the parts that need the Advan data (the second source in Fig 4 and S2 Fig D). Refitted network regressions and the bootstraps draw their own random numbers, so their estimates and intervals differ slightly from run to run.

The R scripts in `code/review5/` and `code/review7/` read the same folders. Each script lists its inputs, outputs, and running time in its first lines. `bash code/review7/run_review7.sh STEP` runs the scripts of `code/review7/` in groups (`checks`, `quick`, `boot`, `network`, `roads`, `periods`, or `all`), with at most `R7_WORKERS` R processes at a time (default 30). The steps that start from the location data need `R7_PINGS`, the folder of the SafeGraph ping files.

The analyses that start from the pings (the time estimator, the individual activity spaces, the bootstrap over devices, the checks of the estimated homes) need the SafeGraph data. With them, the order is: `theta_from_pings.py` (steps `devices` and `raster`), `cpt_from_pings.py`, `pn_weights_from_pings.py` and `pn_combine.py`, `ame_inputs.py`, `review5/review5_devices.py`, `review7/review7_prep.py`, and then the scripts of each analysis below.

## Scripts

Inputs: **S** the shared data and results (after `setup_inputs.py`), **P** public data from `download_data.R` or downloaded by hand, **L** the SafeGraph location data and the device-level files derived from them, **A** the Advan data, **F** the Social Connectedness Index, **R** the aggregate results in `results/`, and **fits** the saved fits of the network regressions. Scripts are in `code/` unless the path says otherwise.

| Script | What it does | In the paper | Inputs |
|---|---|---|---|
| **Setup and public data** | | | |
| `setup_inputs.py` | Puts the shared data and results where the scripts read them | | S |
| `download_data.R` | Downloads the public data | Table 1 | Census API key |
| `tract_points.py` | Internal points of the 2010 tracts (helper) | | P |
| `prepare_dewey_data.R` | Keeps King County in the Advan files and assigns their 2020 block groups to 2010 tracts | | A |
| `review5/review5_prep.py` | Tract and tract-pair covariates of the scripts in `review5/` and `review7/`: centers of population, Lake Washington and Vashon ferry indicators, racial and ethnic dissimilarity, and the clusters of the spatial block bootstrap (already in `results/sensitivity/review5/inputs/`) | | S, P |
| **Time spent in places** | | | |
| `theta_from_pings.py` | Home tracts of the devices and a raster of the tracts (steps `devices` and `raster`). Its other steps build an earlier version of the relational strengths, not used in the paper | | L |
| `cpt_pilot.py` | Pilot of how the gaps between pings affect the estimates | | L |
| `cpt_from_pings.py` | Conservative proportional-time estimator on tracts and on the 250 m grid, and relational strengths for each gap threshold | Methods; S2 Fig A, Table C | L |
| `pn_weights_from_pings.py`, `pn_combine.py` | Relational strengths by period of the day and week and under other allocations of the time between pings | S2 Tables B, T | L |
| `ping_times.py` | Pings by local time | S2 Fig B | L |
| `review5/review5_devices.py` | Estimated homes against night-time tracts, relational strengths of the devices whose homes they corroborate, periods of the day and week on a common set of devices, and other gap thresholds and minimum hours | S2 Tables A, C, T | L |
| `review7/review7_prep.py` | Writes the device-level files of `review5_devices.py` in the form that the R scripts of `review7/` read (they stay with the location data) | | L |
| **Network regression** | | | |
| `ame_inputs.py` | Covariates from public data, and the 397 × 397 matrix of relational strengths | Table 2 | S, P |
| `ame_models.R` | Tobit network regressions: the distance, commuting, transit, controls-only, unadjusted, and adjusted models (models 1 to 6). With `AME_DIAG=1`, as in the paper, the sampler draws the latent variables of the tracts paired with themselves at every iteration | Tables 3, 4; Fig 3; S1 Tables A, B | S |
| `ame_models_rev12.R` | The unadjusted model with controls added one group at a time, the race-adjusted model, three more chains of the unadjusted and adjusted models, and the row-rank likelihood | Table 4; S1 Tables C to E | S, P, fits of `ame_models.R` |
| `run_diag_refits.sh` | Runs the 135 tobit fits of the paper and of the S1 Appendix with `AME_DIAG=1`, then writes their summaries | Tables 3, 4; S1 Appendix | S, P (L for the fits with other gap thresholds) |
| `diag_draws_rev39.py` | Posterior draws of every fit, and posterior means of the jackknife fits, read from the saved fits without R | | fits |
| `network_summaries.py` | Posterior means, credible intervals, Bayes factors, effective sample sizes, Geweke statistics, R-hat over four chains, and the delete-one-cluster jackknife | Tables 3, 4; Fig 3; S1 Tables A to F, I | R |
| `read_rds.py`, `ame_from_rds.py` | Read the saved fits with Python (helpers), and summarize models 1 to 6 | | fits |
| `ame_moran.py` | Spatial autocorrelation of the tract effects | S1 Appendix (Spatial dependence) | fits, P |
| `review5/review5_network.R` | More chains of the race-adjusted model, censoring floors, gap thresholds, priors, a distance spline, differences in income and density, multiplicative effects with posterior predictive checks, and the delete-one-cluster jackknife | S1 Tables D, F, H, I | S, P, fits (L for the gap thresholds) |
| `review5/review5_network_more.R` | More chains of the models with controls added one group at a time, and distances between centers of population | S1 Tables C, F | S, P, fits |
| `review5/review5_diag_refit.R` | Tests the draw of the latent variables of the tracts paired with themselves | S1 Appendix (Latent variables of the tracts paired with themselves) | S, P, fits |
| `review5/review5_typ_rerun.R` | Why the model with the tract types as row and column covariates differed from the adjusted model before that draw | S1 Appendix (same section) | S, P, fits |
| `review5/review5_tobit_fe.py` | Tobit model with fixed effects for origin and destination tracts, and its delete-one-cluster jackknife | S1 Table I | S |
| `review5/review5_glmm.R` | Tweedie mixed models | S1 Table K | S, P |
| `review7/review7_network.R` | Race-adjusted model with the row-rank likelihood | S1 Table E | S, P (fits for the comparison) |
| `review7/review7_car.R` | Network regressions with a conditional autoregressive (CAR) prior for the tract effects, with a Gibbs sampler written in R | S1 Table J | S, P |
| **Gravity models, exposure, and benchmarks** | | | |
| `ppml_gravity.py` | Poisson pseudo-maximum-likelihood (PPML) gravity models with dyad-robust standard errors, used by other scripts as a helper | Results | S |
| `review5/review5_table_a.py` | Gravity models of both mobility sources, specifications (a) to (g) | Fig 3; S2 Table G | S, A |
| `review5/review5_tract.R` | Gravity models and benchmarks for time away from home, refitted in every replicate of a spatial block bootstrap with 20, 40, and 80 clusters | Figs 3, 4; S2 Tables H, J, Q | S, P, A |
| `review5/review5_benchmarks.py` | Gravity benchmarks with commuting, with racial and ethnic dissimilarity, with both, and with a decline with distance that differs by density | S2 Table K | S |
| `review5/review5_periods_boot.py` | Spatial block bootstrap of the measures by period of the day and week | S2 Table T | S |
| `exposure_measures.py` | Tract exposure measures, county isolation and exposure, the decomposition into trips out and visitors in, co-national isolation | Table 5; Figs 4 to 7; S2 Tables S, U | S, P (A for the comparison) |
| `robustness_tract.py` | Gravity benchmark, inverse-distance variants, a common share of time at home, agreement with the second source, co-national isolation | S2 Tables D, U | S, P, A |
| `robustness_rev8.py` | Benchmark variants, departures, shares of time by type of destination, deciles, draws from the ACS margins of error | Table 5; S2 Tables F, K to M, P | S, P, A, L |
| `robustness_rev9.py` | Distance bands, censored pairs, out-degree regression, pairs within 15 km, subtypes of enclave tracts | S1 Table G; S2 Tables I, O | S, P |
| `bootstrap_exposure.py`, `bootstrap_refit.py` | Bootstrap over devices, and the measures under other gap thresholds and minimum hours of assigned time | S2 Tables C, E | L |
| `p2_common.py` | Inputs shared by the `p2_*.py` scripts | | S |
| `p2_counterfactual.py` | Margin-preserving benchmark | Table 5; S2 Table N | S |
| `p2_distance.py` | Other measures of distance | S2 Table J | S, P |
| `p2_advan.py` | Departures from the benchmarks in the second source | S2 Table Q | S, A |
| `p2_pn.py` | Other allocations of the time between pings, and periods of the day and week | S2 Tables B, T | S |
| `p2_acs_error.py` | Residential gap corrected for the sampling error of the ACS | S2 Appendix (Error of the ACS estimates) | S |
| **Other analyses of the revision** | | | |
| `review7/review7_common.R` | Inputs and functions shared by the R scripts of `review7/` | | S |
| `review7/run_review7.sh` | Runs the R scripts of `review7/`, one log per script | | |
| `review7/review7_coverage.R` | Device coverage and the foreign-born share, with income, density, land area, and racial composition held fixed | S2 Appendix (Pings, devices, and coverage) | S, P |
| `review7/review7_homes.R` | Intervals of the main measures with homes checked against night-time tracts | S2 Table A | S, L |
| `review7/review7_types.R` | Tract types from deciles, and tract types redrawn from the ACS margins of error | S2 Tables F, P | S, P |
| `review7/review7_roads.R` | Road distances between tracts, and the main comparisons with them | S2 Tables H, J | S, P (OpenStreetMap) |
| `review7/review7_periods.R` | Periods of the day and week without the weeks of Thanksgiving and from Christmas to New Year | S2 Table T | L |
| `review7/review7_conational.R` | Co-national isolation corrected for the sampling error of the ACS | S2 Table U | S, P |
| `review7/review7_scale.R` | County gaps with larger spatial units | S2 Table R | S |
| `review7/review7_activity.R` | Individual activity spaces of the devices whose homes agree with their night-time tracts | S2 Table W | L |
| **Individual activity spaces** | | | |
| `activity_spaces.py` | Level-γ activity spaces on the 250 m grid, their size by type of home tract, and exposure over them | S2 Table V, Fig G | L |
| `activity_space_summaries.py`, `activity_space_tract_clustered.py` | Summaries by type of home tract, with standard errors clustered by home tract | S2 Table V, Fig G | L |
| `activity_space_robustness.py`, `activity_space_floor.py`, `home_cell_agreement.py` | Variants and checks | S2 Table W | L |
| **Ties to countries of origin** | | | |
| `sci_by_tract.py`, `sci_twoway_se.py` | The index on the tracts, rank correlations, and panel regressions with clustered standard errors | S2 Fig F | F, P |
| **Figures** | | | |
| `figures/plosfig.py` | Shared figure style | | |
| `figures/fig_schematic_rev40.py` | Fig 1 | Fig 1 | |
| `figures/make_figures_rev40.py` | Maps and figures of tracts | Figs 2, 5; S2 Figs C, D, F | S, R, P (S2 Fig D needs A, S2 Fig F needs F) |
| `figures/figs_rev40.py` | Network regressions, exposure measures, and departures from the benchmarks | Figs 3, 4, 6 | S, R (A for the second source in Fig 4) |
| `figures/fig_sources_rev32.py` | Sources of exposure by tract type and income | Fig 7 | S |
| `figures/fig_activity_spaces_rev40.py` | Intervals between pings, and individual activity spaces | S2 Figs A, G | R |
| `figures/fig_ping_times_rev40.py` | Pings by local time | S2 Fig B | R |
| `figures/fig_trace_plots.py` | Trace plots of the network regressions | S1 Figs A1 to A7 | R |
| `fig_conational_rev11.py`, `plosfig.py` | Co-national isolation, from `results/sensitivity/robustness_tract.json` or from the table of the S2 Appendix | S2 Fig E | R |
| **Earlier versions, kept from version 1.0.0** | | | |
| `psi_summaries.py` | Log odds ratios from the fits of version 1.0.0, whose sampler kept the latent variables of the tracts paired with themselves at their starting values (`results/ame/`) | | R |
| `p2_spatial_bootstrap.py`, `p2_periods_boot.py` | Spatial block bootstraps in Python, replaced by `review5/review5_tract.R` and `review5/review5_periods_boot.py` | | S, P |
| `p2_race_boot.py` | Nativity and racial and ethnic composition estimated jointly, replaced by the gravity models with racial and ethnic dissimilarity of `review5/` | | S, P |
| `review5/review5_network_means.py` | Summaries of the fits of `review5/` before the draw of the latent variables of the tracts paired with themselves, replaced by `diag_draws_rev39.py` and `network_summaries.py` | | fits |

The scripts are those used for the paper, with the folders given as arguments or environment variables. `exposure_measures.py` accepts `none` in place of the second-source file.

## Software

The analysis used Python 3 with numpy, pandas, scipy, scikit-learn, and matplotlib (`requirements.txt`), and R 4.6.1 with amen 1.4.5, coda 0.19.4.1, fixest 0.14.2, glmmTMB 1.1.15.2, sf 1.1.4, dodgr 0.5.0, data.table, and jsonlite. `download_data.R` uses jsonlite, and `prepare_dewey_data.R` uses arrow and dplyr. The R scripts change a local copy of `amen::ame` when they run (the installed package is not changed): the tobit starting values work with R 4.3 and later, the draws of the tract effects are kept, and with `AME_DIAG=1` the latent variables of the tracts paired with themselves are drawn at every iteration. `ame_models.R` explains the three changes.

## License

The code is released under the MIT License (`LICENSE`). The data and results are released under the Creative Commons Attribution 4.0 International license (`LICENSE-DATA.md`). The ACS tables in `data/acs/` are public data of the US Census Bureau.

## Citation

Please cite the article and this repository:

> Marquez N, Curran S, Dobra A. Data and code for: Beyond the immigrant enclave: Activity space segregation between immigrant and native neighborhoods (version 1.1.0) [Data set]. Zenodo; 2026. <https://doi.org/10.5281/zenodo.25219197>

Each version of the repository has its own DOI on Zenodo, and the Zenodo record lists all of them. Version 1.0.0, which accompanied the submitted manuscript, is at <https://doi.org/10.5281/zenodo.25114816>.

## Contact

Adrian Dobra, Department of Statistics, University of Washington (adobra@uw.edu).
