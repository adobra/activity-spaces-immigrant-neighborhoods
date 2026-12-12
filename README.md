# Beyond the immigrant enclave: data and code

Data and code for

> Marquez N, Curran S, Dobra A. Beyond the immigrant enclave: Activity space segregation between immigrant and native neighborhoods. Submitted to *PLOS ONE*.

The study estimates where the residents of each census tract of King County, Washington, spend their time, from the mobile phone locations of 75,314 residents (SafeGraph, November 2018 to January 2019). It compares immigrant enclave tracts and native tracts with network regressions, gravity models, and mobility-based exposure measures.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25114816.svg)](https://doi.org/10.5281/zenodo.25114816)

## Contents

| Folder | Contents |
|---|---|
| [`data/`](data/README.md) | Relational strengths between the 397 populated 2010 census tracts of King County (overall, by period of the day and week, and under other allocations of time), tract-level measures and covariates, tract-pair covariates, and the American Community Survey (ACS) tables used |
| [`results/`](results/README.md) | Aggregate results behind the tables and figures: posterior summaries and draws of the network regressions, bootstrap replicates, robustness checks, and summaries of the individual activity spaces |
| `code/` | The Python and R scripts of the analysis (listed below) |

## Data that are not included

**SafeGraph location data.** Our data access agreement does not allow us to share the pings or the estimated home locations of the devices. Other researchers can obtain these data only from SafeGraph Inc. The repository holds no data on individual devices. Each row of relational strengths averages the devices of one home tract (at least 34 devices, or at least 20 for a period of the day and week). The other files derived from these data hold counts or averages over tracts or over all devices.

**Advan Neighborhood Patterns Plus.** The second mobility source is licensed, and we cannot redistribute it or tract-level data derived from it. Other researchers can obtain it from Dewey Data (Advan Research, Foot Traffic / Neighborhood Patterns Plus, <https://doi.org/10.82551/HYH5-PC45>). `code/prepare_dewey_data.R` prepares it for the analysis.

**Social Connectedness Index.** Meta's index is public (<https://data.humdata.org/dataset/social-connectedness-index>). `code/sci_by_tract.py` puts it on the tracts, and `results/ties/` holds the test statistics.

**Other public data.** `code/download_data.R` downloads the TIGER/Line tracts, the LODES commuting flows, the EPA Smart Location Database, and the ACS tables (it needs a free Census API key in `~/.Renviron`). The ACS tables that the analysis uses are also in `data/acs/`. Two Census files are downloaded by hand and unzipped into the project's `Data/` folder: the cartographic boundary file of Washington's tracts, `cb_2019_53_tract_500k` (for the maps), and King County's area water, `tl_2019_53033_areawater` (for `p2_distance.py`).

## Reproducing the results

The scripts read a project folder (`PROJECT_DIR`, with `Data/` for public inputs and `Analysis/` for results) and a folder of aggregates derived from the location data (`SAFEGRAPH_DIR`). `code/setup_inputs.py` fills both with the data and results of this repository, so that the analyses of tracts and tract pairs can be rerun without the location data. It does not overwrite existing files unless it is given `--force`.

```bash
python3 code/setup_inputs.py . work/project work/safegraph
export PROJECT_DIR=$PWD/work/project SAFEGRAPH_DIR=$PWD/work/safegraph
Rscript code/download_data.R --dest=$PROJECT_DIR/Data      # public data not in the repository
mkdir -p out
```

Some examples:

```bash
# Network regressions (each model takes from several minutes to an hour)
Rscript code/ame_models.R
Rscript code/ame_models_rev12.R m7 m8 m9 m10
python3 code/ame_from_rds.py $SAFEGRAPH_DIR/derived/ame/fits $PROJECT_DIR/Analysis/ame

# Gravity models
python3 code/ppml_gravity.py $SAFEGRAPH_DIR/derived/ame/theta_397.csv $PROJECT_DIR/Analysis/ame/inputs out/ppml_gravity.csv

# Exposure measures ("none" skips the comparison with the licensed second source)
python3 code/exposure_measures.py $PROJECT_DIR/Data $SAFEGRAPH_DIR/derived/safegraph_pings/theta_cpt60.npz none out/exposure

# Further checks (written to $PROJECT_DIR/Analysis/sensitivity/further_analyses, or to OUT_DIR if it is set)
python3 code/p2_counterfactual.py
python3 code/p2_pn.py
python3 code/p2_spatial_bootstrap.py 40 200 1 out/spatial_bootstrap.json     # 40 clusters, 200 replicates, seed 1
```

From the shared data, `exposure_measures.py` reproduces the tract measures of `data/tracts.csv` and the county summaries in `results/exposure/exposure_summary.json` exactly, and `ppml_gravity.py` and `p2_pn.py` reproduce the published estimates to within rounding error. The bootstrap scripts draw their own replicates, so their intervals differ slightly from run to run.

The analyses that start from the pings (the time estimator, the individual activity spaces, the bootstrap over devices) need the SafeGraph data. With them, the order is: `theta_from_pings.py` (steps `devices` and `raster`), `cpt_from_pings.py`, `pn_weights_from_pings.py` and `pn_combine.py`, `ame_inputs.py`, and then the scripts of each analysis below.

## Scripts

Inputs: **S**, the shared data (after `setup_inputs.py`); **P**, public data from `download_data.R`; **L**, the SafeGraph location data; **A**, the Advan data; **F**, the Social Connectedness Index; **R**, the aggregate results in `results/`.

| Script | What it does | In the paper | Inputs |
|---|---|---|---|
| **Setup and public data** | | | |
| `setup_inputs.py` | Puts the shared data where the scripts read them | | S |
| `download_data.R` | Downloads the public data | Table 1 | Census API key |
| `tract_points.py` | Internal points of the 2010 tracts (helper) | | P |
| `prepare_dewey_data.R` | Keeps King County in the Advan files and assigns their 2020 block groups to 2010 tracts | | A |
| **Time spent in places** | | | |
| `theta_from_pings.py` | Home tracts of the devices and a raster of the tracts (steps `devices` and `raster`). Its other steps build an earlier version of the relational strengths, not used in the paper | | L |
| `cpt_pilot.py` | Pilot of how the gaps between pings affect the estimates | | L |
| `cpt_from_pings.py` | Conservative proportional-time estimator on tracts and on the 250 m grid, and relational strengths for each gap threshold | Methods; S2 Fig A, Table G | L |
| `pn_weights_from_pings.py`, `pn_combine.py` | Relational strengths by period of the day and week and under other allocations of the time between pings | S2 Tables T, U | L |
| `ping_times.py` | Pings by local time | S2 Fig B | L |
| **Network regression** | | | |
| `ame_inputs.py` | Covariates from public data, and the 397 × 397 matrix of relational strengths | Table 2 | S, P |
| `ame_models.R` | Tobit network regressions (additive and multiplicative effects models 1 to 6) | Table 3, Fig 4, S1 Appendix | S |
| `ame_models_rev12.R` | Stepwise models, racial and ethnic dissimilarity, more chains, rank likelihood | S1 Appendix, Tables C to E | S, fits of `ame_models.R` |
| `read_rds.py`, `ame_from_rds.py` | Posterior summaries and contrasts between types of tract pairs from the saved fits, without R | Table 3 | fits |
| `psi_summaries.py` | Log odds ratios of the types of tract pairs from the posterior draws | Tables 3, 6 | R |
| `ame_report_rev11.py` | Table 3 and Fig 4 | Table 3, Fig 4 | R |
| `ame_moran.py` | Spatial autocorrelation of the tract effects | S1 Appendix | fits, P |
| **Gravity models, exposure, and benchmarks** | | | |
| `ppml_gravity.py` | Poisson pseudo-maximum-likelihood (PPML) gravity models of the relational strengths | Results | S |
| `exposure_measures.py` | Tract exposure measures, county isolation and exposure, the decomposition into trips out and visitors in, co-national isolation | Table 4, Figs 5 to 8 | S, P (A for the comparison) |
| `robustness_tract.py` | Gravity benchmark, inverse-distance variants, a common share of time at home, agreement with the second source, co-national isolation | S2 Tables E, I | S, P, A |
| `robustness_rev8.py` | Benchmark variants, gravity models of both sources, deciles, ACS margins of error | S2 Tables A to D, J, K | S, P, A, L |
| `robustness_rev9.py` | Distance bands, censored pairs, out-degree regression, pairs within 15 km, subtypes of enclave tracts | S2 Tables L to N | S, P |
| `bootstrap_exposure.py`, `bootstrap_refit.py` | Bootstrap over devices, and the measures under other gap thresholds and minimum hours of assigned time | S2 Tables F, G | L |
| `p2_common.py` | Inputs shared by the `p2_*.py` scripts | | S |
| `p2_counterfactual.py` | Margin-preserving benchmark | S2 Table P | S |
| `p2_spatial_bootstrap.py` | Spatial block bootstrap | S2 Table Q | S, P |
| `p2_distance.py` | Other measures of distance | S2 Table R | S, P |
| `p2_advan.py` | Departures from geography in the second source | S2 Table S | S, A |
| `p2_pn.py` | Other allocations of the time between pings, and periods of the day and week | S2 Tables T, U | S |
| `p2_periods_boot.py` | Spatial block bootstrap for the periods of the day and week | S2 Table U | S, P |
| `p2_race_boot.py` | Nativity and racial and ethnic composition estimated jointly | Results, Table 6 | S, P |
| `p2_acs_error.py` | Residential gap corrected for the sampling error of the ACS | S2 Appendix | S |
| **Individual activity spaces** | | | |
| `activity_spaces.py` | Level-γ activity spaces on the 250 m grid, their size by type of home tract, and exposure over them | Table 5, Fig 9 | L |
| `activity_space_summaries.py`, `activity_space_tract_clustered.py` | Summaries by type of home tract, with standard errors clustered by home tract | Table 5, Fig 9 | L |
| `activity_space_robustness.py`, `activity_space_floor.py`, `home_cell_agreement.py` | Variants and checks | S2 Table H | L |
| **Ties to countries of origin** | | | |
| `sci_by_tract.py`, `sci_twoway_se.py` | The index on the tracts, rank correlations, and panel regressions with clustered standard errors | Fig 12 | F, P |
| **Figures** | | | |
| `plosfig.py` | Shared figure style | | |
| `fig_schematic_rev11.py` | Fig 1 | Fig 1 | |
| `make_figures_rev11.py` | Figs 2, 3, 6, 7, 11, 12 and S2 Fig C | | S, R, P (Fig 11 needs A, Fig 12 needs F) |
| `fig_exposure_rev11.py` | Fig 5 | | S, R, A |
| `fig_sources_rev11.py` | Fig 8 | | S |
| `fig_activity_spaces_rev11.py` | Fig 9 and S2 Fig A | | R |
| `fig_conational_rev11.py` | Fig 10, from the co-national table of the S2 Appendix | | S2 Appendix |
| `fig_ping_times_rev11.py` | S2 Fig B | | R |

The scripts are those used for the paper, with the folders given as arguments or environment variables. `exposure_measures.py` also accepts `none` in place of the second-source file.

## Software

The analysis used Python 3 with numpy, pandas, scipy, scikit-learn, and matplotlib (`requirements.txt`), and R 4.6.1 with amen 1.4.5 and coda 0.19.4.1. `download_data.R` also uses jsonlite, and `prepare_dewey_data.R` uses arrow and dplyr.

## License

The code is released under the MIT License (`LICENSE`). The data and results are released under the Creative Commons Attribution 4.0 International license (`LICENSE-DATA.md`). The ACS tables in `data/acs/` are public data of the US Census Bureau.

## Citation

Please cite the article and this repository:

> Marquez N, Curran S, Dobra A. Data and code for: Beyond the immigrant enclave: Activity space segregation between immigrant and native neighborhoods [Data set]. Zenodo; 2026. <https://doi.org/10.5281/zenodo.25114816>

This DOI identifies version 1.0.0. The Zenodo record lists later versions, if any.

## Contact

Adrian Dobra, Department of Statistics, University of Washington (adobra@uw.edu).
