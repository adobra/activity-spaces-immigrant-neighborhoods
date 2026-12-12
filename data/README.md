# Data

All files describe the 397 populated 2010 census tracts of King County, Washington. Tracts are identified by their 11-digit 2010 GEOID (state 53, county 033, tract). The relational strengths and the device counts come from the SafeGraph mobile phone locations of November 2018 to January 2019. The other variables come from public data. Shares are fractions between 0 and 1, not percentages.

| File | Rows | Contents |
|---|---|---|
| `tracts.csv` | 397 | One row per tract: type, population, covariates, device counts, exposure measures, benchmarks |
| `relational_strengths.csv.gz` | 157,609 | One row per ordered pair of tracts (397 × 397, home tract included): relational strengths overall and by period of the day and week |
| `relational_strengths_allocations.csv.gz` | 157,609 | The same pairs: relational strengths under other allocations of the time between pings (S2 Appendix, Table T) |
| `tract_pairs.csv.gz` | 157,212 | One row per ordered pair of different tracts (397 × 396): distance and commuters |
| `acs/` | | ACS tables for King County's tracts |

The rows of `tracts.csv` and the pairs of the relational-strength files are in the order that the analysis code uses (the order of the tracts in the matrix of relational strengths).

## How the relational strengths were estimated

For each device, SafeGraph estimates a home block group, which gives the home tract. The time between two consecutive pings of a device is assigned to a tract only if both pings are in that tract and the interval is no longer than 60 minutes (the conservative proportional-time estimator of Dong, Chen and Dobra, 2021). Pings with a reported accuracy worse than 100 m and isolated jumps faster than 50 m/s are dropped first. The *assigned time* of a device is the time assigned to the tracts of King County. The devices used are those with a home in one of the 397 populated tracts and at least one hour of assigned time: 75,314 devices.

The relational strength from tract *j* to tract *k*, θ<sub>j,k</sub>, is the share of their assigned time that the devices of tract *j* spend in tract *k*, averaged over these devices. Each device's shares sum to 1 over the 398 tracts of the county. The rows here sum to between 0.989 and 1 because the county's unpopulated tract (53033990100) is left out. The analysis rescales each row to sum to 1 over the 397 tracts (θ̃<sub>j,k</sub> = θ<sub>j,k</sub> / Σ<sub>l</sub> θ<sub>j,l</sub>).

Every row averages at least 34 devices, and at least 20 devices for a period of the day and week (see the device counts in `tracts.csv`).

## `relational_strengths.csv.gz`

| Column | Description |
|---|---|
| `home_tract10` | Home tract *j* (origin) |
| `dest_tract10` | Tract *k* where time is spent (destination); equal to `home_tract10` for the time in the home tract |
| `theta` | Relational strength θ<sub>j,k</sub>, all assigned time |
| `theta_weekday_working_hours` | The same for the time in intervals that start on weekdays from 9 a.m. to 5 p.m. (Pacific time), over the devices with at least one hour of assigned time in that period |
| `theta_weekday_evening` | Weekdays from 5 p.m. to 10 p.m. |
| `theta_weekend_holiday` | Weekends and holidays from 9 a.m. to 10 p.m. The holidays are Thanksgiving and the day after, December 24, 25 and 31, January 1, and Martin Luther King Jr. Day |
| `theta_night` | Any day from 10 p.m. to 9 a.m. |

## `relational_strengths_allocations.csv.gz`

The same devices as `theta`. Short intervals (60 minutes or less) whose two pings are in different tracts are discarded by the main estimator. Here they are allocated:

| Column | Description |
|---|---|
| `home_tract10`, `dest_tract10` | As above |
| `theta_midpoint` | Half of each short interval between two tracts to each tract |
| `theta_first_tract` | The whole interval to the tract of the first ping |
| `theta_second_tract` | The whole interval to the tract of the second ping |
| `theta_neighbor_correction` | Main estimator after moving a single ping to the tract of its two neighbors (each within 60 minutes) when both neighbors lie in the same other tract and the ping lies within its reported accuracy of a tract boundary |

## `tract_pairs.csv.gz`

| Column | Description |
|---|---|
| `home_tract10`, `dest_tract10` | Origin and destination tracts (different tracts only) |
| `dist_km` | Great-circle distance in km between the internal points of the two tracts (TIGER/Line 2019) |
| `commuters` | Workers who live in the origin tract and work in the destination tract (LODES 2018, all jobs) |

## `tracts.csv`

Exposure measures are rounded to five decimals, as the analysis code writes them.

| Column | Description |
|---|---|
| `tract10` | Tract |
| `group` | Type of tract: `enclave` (top quartile of the foreign-born share, above 29.8%), `native` (bottom quartile, 13.4% or less), `mixed` (the others) |
| `pop` | Population (ACS 2015–2019, B05002) |
| `fb` | Foreign-born population (ACS 2015–2019, B05002) |
| `pi` | Foreign-born share, `fb / pop` |
| `mhi` | Median household income in dollars (ACS 2015–2019, B19013) |
| `income_q` | Quartile of `mhi` over the 397 tracts, `Q1` (lowest) to `Q4` |
| `land_km2` | Land area in km² (TIGER/Line 2019) |
| `density` | Population per km² of land |
| `transit_freq` | Transit service: trips per hour in the weekday evening peak (4 to 7 p.m.) on routes stopping within a quarter mile, from the EPA Smart Location Database (schedules of early 2020), averaged over the tract's block groups weighted by land area. No service counts as 0 |
| `jobs_kc_residents` | Jobs in the tract held by residents of King County (LODES 2018) |
| `devices` | Devices with a home in the tract and at least one hour of assigned time |
| `devices_weekday_working_hours`, `devices_weekday_evening`, `devices_weekend_holiday`, `devices_night` | The same, counting devices with at least one hour of assigned time in each period |
| `out_degree` | Σ<sub>k≠j</sub> θ<sub>j,k</sub>: the share of residents' assigned time spent in the other 396 populated tracts |
| `in_degree` | Σ<sub>j≠k</sub> θ<sub>j,k</sub>: the sum of the relational strengths of all other tracts to this tract |
| `home_time` | θ̃<sub>j,j</sub>, the share of residents' time spent in the home tract |
| `res` | Residential measure, the foreign-born share of the tract (equal to `pi`) |
| `dist` | Distance-based benchmark: foreign-born share of the other tracts, weighted by population over distance (distance floor 0.1 km) |
| `act` | Activity-space measure over all time: Σ<sub>k</sub> θ̃<sub>j,k</sub> π<sub>k</sub> |
| `away` | Away-from-home measure: the same over the other tracts, rescaled to sum to 1 |
| `dec_within`, `dec_out`, `dec_in` | Decomposition of exposure (after Zhang and Cheng, 2025) into contact with fellow residents in the home tract, with the residents of the tracts visited (trips out), and with visitors from other tracts (visitors in). With w<sub>j,k</sub> = p<sub>j</sub> θ̃<sub>j,k</sub>, the three terms w<sub>j,j</sub> π<sub>j</sub>, Σ<sub>k≠j</sub> w<sub>j,k</sub> π<sub>k</sub> and Σ<sub>k≠j</sub> w<sub>k,j</sub> π<sub>k</sub>, each divided by w<sub>j,j</sub> + Σ<sub>k≠j</sub> w<sub>j,k</sub> + Σ<sub>k≠j</sub> w<sub>k,j</sub> |
| `dec_total` | Decomposed exposure, `dec_within + dec_out + dec_in` |
| `comp_out` | Foreign-born share of the tracts that residents visit (trips out), time-weighted (equal to `away`) |
| `comp_in` | Foreign-born share of the home tracts of the visitors (visitors in), time-weighted |
| `time_out_share`, `time_in_share` | Residents' time in other tracts and visitors' time in the tract, as shares of the denominator of the decomposition |
| `gravity_out` | Gravity benchmark for trips out: the foreign-born share of the tracts residents would visit away from home under a PPML model of the relational strengths with origin fixed effects, a natural spline in log distance (4 degrees of freedom), and the log population and log(1 + jobs) of the destination |
| `gravity_in` | Gravity benchmark for visitors in: the foreign-born share of the home tracts of the visitors that the same model predicts, each origin contributing in proportion to its population times its share of time away from home |
| `gravity_nojobs_out`, `gravity_nojobs_in` | The same benchmark without jobs |
| `gravity_distance_out`, `gravity_distance_in` | The same benchmark with distance alone |
| `invdist_e_out`, `invdist_e_in` (e = 0.5, 1.0, 1.5, 2.0, 3.0) | Benchmarks with weights proportional to population times distance to the power −e (`invdist_1.0_out` equals `dist` up to rounding) |
| `out_share` | Mean over the tract's devices of their time outside King County (intervals of 60 minutes or less with both pings outside the county), as a share of that time plus their assigned time |
| `trans_share` | Mean share of transitions, the intervals of 60 minutes or less whose two pings are in different places, as a share of assigned time plus transitions |
| `safe_share` | Mean share of assigned time whose two pings both lie farther from a tract boundary than their reported accuracy |
| `pi_share` | Mean upper bound on the share of assigned time placed in the wrong tract, for a circular Gaussian location error whose 68% radius is the reported accuracy |

## `acs/`

Five-year estimates of the 2015–2019 American Community Survey for the census tracts of King County, as returned by the Census API, each with a file of variable labels: B01003 (total population), B03002 (Hispanic or Latino origin by race), B05002 (place of birth by nativity and citizenship status), B05006 (place of birth for the foreign-born population), and B19013 (median household income). These are public data of the US Census Bureau.

## References

Dong Z, Chen Y-C, Dobra A. A statistical framework for measuring the temporal stability of human mobility patterns. Journal of Applied Statistics. 2021;48(1):105–123. <https://doi.org/10.1080/02664763.2019.1711363>

Zhang Y, Cheng S. Mobility-based segregation in U.S. metropolitan areas. Demography. 2025;62(4):1237–1265. <https://doi.org/10.1215/00703370-12193739>
