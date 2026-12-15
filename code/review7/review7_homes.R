# review7_homes.R  (review 7, F3)
# Intervals for the log odds ratios of the gravity models when estimated homes are checked against night-time tracts
# (S2 Table A). Three versions of the relational strengths (made by code/review5/review5_devices.py, exported to CSV by
# code/review7/review7_prep.py):
#   all    every device (the paper)
#   corr   the devices whose night-time tract is their estimated home tract ("agree" in S2 Table A)
#   night  the devices observed at night, with their night-time tract as their home ("night-time home")
# For each: the gravity models of the flows (a) to (e) of S2 Table G, their log odds ratios, the reduction of psi_EN by
# the racial and ethnic dissimilarity (adjusted minus race-adjusted), and the excess of the gap away from home over the
# gravity and margin-preserving benchmarks with the departures of the trips out. Dyad-robust 95% confidence intervals for
# the log odds ratios (as in S2 Table G) and spatial-bootstrap 95% intervals for everything (as in S2 Table H).
#
# Run from a terminal:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_homes.R check                 # a few minutes: full data and 2 replicates
#   Rscript code/review7/review7_homes.R run 1000 30          # about 35 to 45 minutes with 30 workers
# Inputs: ~/safegraph2_data/derived/review7/theta_397_corr.csv, theta_397_night.csv (and theta_397.csv)
# Outputs: Analysis/sensitivity/review7/homes_summary.csv, homes_reps_K40.csv (and K20, K80)

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))
need(c("splines", "parallel", "fixest"))
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)
ra <- run_args(1000L, 20L)

VERS <- c(all = R7$theta, corr = file.path(R7$priv7, "theta_397_corr.csv"), night = file.path(R7$priv7, "theta_397_night.csv"))
OBS <- list(); MARG <- list()
for (v in names(VERS)) {
  Y <- rowshares(read_theta(VERS[[v]], ids))
  MATS[[paste0("Y_", v)]] <- Y
  A <- away_shares(Y)
  MATS[[paste0("A_", v)]] <- A
  OBS[[v]] <- as.vector(A %*% pi_)
  MARG[[v]] <- list(R = rowSums(Y * offd), C = colSums(Y * offd))
}
FLOW <- list(a = INTER, b = c(INTER, NSg), c = c(INTER, NSg, "COMM"), d = c(INTER, NSg, "COMM", "DINC", "DDENS"),
             e = c(INTER, NSg, "COMM", "DINC", "DDENS", "RACE"))
GRAV <- c(NSg, "LPOP", "LJOBS")
COLS <- unique(c(paste0("Y_", names(VERS)), paste0("A_", names(VERS)), unlist(FLOW), GRAV))

stats_fun <- function(idx, ab) {
  df <- pairs_df(ab, idx, COLS)
  res <- c()
  g0 <- function(nm) if (nm %in% names(res)) res[[nm]] else NA_real_
  tE <- typ[idx]
  for (v in names(VERS)) {
    for (s in names(FLOW)) {
      b <- safe_ppml(df, paste0("Y_", v), FLOW[[s]], "fo + fd")
      if (!is.null(b)) res <- c(res, psis(b, sprintf("%s_%s_", v, s)))
    }
    res[paste0(v, "_reduction_psi_EN")] <- g0(paste0(v, "_d_psi_EN")) - g0(paste0(v, "_e_psi_EN"))
    o <- OBS[[v]]
    res[paste0(v, "_gap_obs")] <- gap(o, idx)
    bg <- fit_for_prediction(df, paste0("A_", v), GRAV, "fo", paste0("grav_", v))
    if (!is.null(bg)) {
      Eb <- as.vector(predict_shares(bg, GRAV) %*% pi_)
      dep <- 100 * (o - Eb)
      res[paste0(v, "_excess_grav")] <- gap(o, idx) - gap(Eb, idx)
      res[paste0(v, "_dep_grav_E")] <- mean_if(dep[idx], tE == "E")
      res[paste0(v, "_dep_grav_N")] <- mean_if(dep[idx], tE == "N")
    }
    W <- margin_preserving(df, paste0("Y_", v), NSg, character(0), MARG[[v]]$R, MARG[[v]]$C, paste0("mp_", v))
    if (!is.null(W)) {
      Eb <- as.vector(W %*% pi_)
      dep <- 100 * (o - Eb)
      res[paste0(v, "_excess_mp")] <- gap(o, idx) - gap(Eb, idx)
      res[paste0(v, "_dep_mp_E")] <- mean_if(dep[idx], tE == "E")
      res[paste0(v, "_dep_mp_N")] <- mean_if(dep[idx], tE == "N")
    }
  }
  res
}

t0 <- Sys.time()
STORE <- TRUE
full <- stats_fun(seq_len(n), all_pairs)
STORE <- FALSE
say("Full data: %d statistics in %.0f seconds", length(full), as.numeric(difftime(Sys.time(), t0, units = "secs")))
# dyad-robust intervals of the log odds ratios on the full data
dfull <- pairs_df(all_pairs, seq_len(n), COLS)
DR <- list()
for (v in names(VERS)) for (s in names(FLOW)) {
  fit <- tryCatch(ppml_dyad(dfull, paste0("Y_", v), FLOW[[s]]), error = function(e) NULL)
  if (is.null(fit)) next
  for (q in list(c("psi_EN", "E2E"), c("psi_MN", "M2M"))) {
    w <- setNames(1, q[2])
    DR[[length(DR) + 1]] <- data.frame(statistic = sprintf("%s_%s_%s", v, s, q[1]), t(lin(fit, w)))
  }
  w <- c(E2E = 1, M2M = 1, E2M = -1, M2E = -1)
  DR[[length(DR) + 1]] <- data.frame(statistic = sprintf("%s_%s_psi_EM", v, s), t(lin(fit, w)))
}
DR <- do.call(rbind, DR)
names(DR)[names(DR) %in% c("lo", "hi", "se")] <- paste0("dyad_", names(DR)[names(DR) %in% c("lo", "hi", "se")])
show <- c("all_d_psi_EN", "all_e_psi_EN", "corr_d_psi_EN", "corr_e_psi_EN", "night_d_psi_EN", "night_e_psi_EN",
          "all_excess_grav", "corr_excess_grav", "night_excess_grav", "all_dep_grav_N", "corr_dep_grav_N")
print(round(full[show], 3))
say("Published (S2 Tables A and G): all d 0.36 (0.19 to 0.53), e 0.18; agree d 0.40, e 0.26; excess 0.45 (all).")
S <- spatial_bootstrap(stats_fun, full, boot_runs(ra$mode, ra$B), if (ra$mode == "check") 1L else ra$workers,
                       tag = "homes", save_reps = ra$mode == "run")
W <- reshape(S[, c("K", "statistic", "lo", "hi")], idvar = "statistic", timevar = "K", direction = "wide")
OUT <- merge(data.frame(statistic = names(full), estimate = unname(full)), DR[, c("statistic", "dyad_se", "dyad_lo", "dyad_hi")],
             by = "statistic", all.x = TRUE)
OUT <- merge(OUT, W, by = "statistic", all.x = TRUE)
if (ra$mode == "run") {
  write.csv(OUT, file.path(R7$out, "homes_summary.csv"), row.names = FALSE)
  say("Wrote %s", file.path(R7$out, "homes_summary.csv"))
} else {
  print(OUT[OUT$statistic %in% show, ], digits = 3)
  say("Check finished. If the two test replicates have all statistics, start the full run.")
}
