# Changes

## Version 1.1.0 (14 December 2026)

This version accompanies the revised manuscript. Table and figure numbers follow the revised manuscript and its S1 and S2 Appendices. DOI: <https://doi.org/10.5281/zenodo.25219197>.

**Network regressions.** amen's tobit sampler never updates the latent variables of the tracts paired with themselves (the diagonal of the latent matrix), which keep their starting values. The fits of the paper now draw them at every iteration from their model distribution, as amen does for its normal family (`AME_DIAG=1` in `ame_models.R`, `ame_models_rev12.R`, `review5/review5_network.R`, and `review5/review5_network_more.R`). `review5/review5_diag_refit.R` tests the change. All 135 tobit fits were refitted (`run_diag_refits.sh`). Their posterior draws are in `results/diag/draws_rev39.csv.gz` (`diag_draws_rev39.py`) and their summaries in `results/diag/summaries/` (`network_summaries.py`). The fits of version 1.0.0 stay in `results/ame/` for comparison.

**New analyses** (`code/review5/`, `code/review7/`, and their results in `results/sensitivity/review5/` and `results/sensitivity/review7/`):

- gravity models of both mobility sources and their spatial block bootstrap with 20, 40, and 80 clusters, with the models and benchmarks refitted in every replicate
- a delete-one-cluster jackknife of the network regressions, more chains, other censoring floors, priors, gap thresholds, and specifications, posterior predictive checks, a tobit model with fixed effects for origin and destination tracts, Tweedie mixed models, and a conditional autoregressive prior for the tract effects
- the race-adjusted network regression with the row-rank likelihood
- estimated homes checked against night-time tracts, device coverage, tract types from deciles and from draws of the ACS margins of error, road distances, periods of the day and week without the holiday weeks, co-national isolation corrected for the sampling error of the ACS, larger spatial units, and the individual activity spaces of the devices whose homes agree with their night-time tracts

**Figures.** The figure scripts of the revised manuscript are in `code/figures/`, with a trace-plot script for S1 Appendix (`fig_trace_plots.py`). They replace `fig_activity_spaces_rev11.py`, `fig_exposure_rev11.py`, `fig_ping_times_rev11.py`, `fig_schematic_rev11.py`, `fig_sources_rev11.py`, `make_figures_rev11.py`, and `ame_report_rev11.py`, which are removed. `fig_conational_rev11.py` still draws S2 Fig E, now from `results/sensitivity/robustness_tract.json` (or from the table of the S2 Appendix).

**Other changes.** `setup_inputs.py` copies `results/diag/` into the project folder. `ame_moran.py` finds the matrix of relational strengths for the refitted models. All scripts read their folders from `PROJECT_DIR` and `SAFEGRAPH_DIR` (or from arguments). The README maps every script to the tables and figures of the revised manuscript.

`data/` is unchanged.

## Version 1.0.0 (11 December 2026)

First release, with the submitted manuscript. DOI: <https://doi.org/10.5281/zenodo.25114816>.
