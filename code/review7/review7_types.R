# review7_types.R  (review 7, F4)
# The log odds ratios of the gravity models with other definitions of the types of tracts.
# 1. Deciles: enclave tracts are the top decile of the foreign-born share (at least its 90th percentile, 40 tracts) and
#    native tracts the bottom decile (at most its 10th percentile, 40 tracts), as in S2 Table P. Gravity models (a) to
#    (e) of S2 Table G with these types, dyad-robust 95% confidence intervals, and spatial-bootstrap 95% intervals.
# 2. Census redraws: the foreign-born and total counts of every tract are drawn 1,000 times from normal distributions
#    with the published margins of error (B05002, 90% level), as in S2 Table F; in every draw the quartile types are
#    reassigned, the gravity models (b) to (e) are refitted, and so is the foreign-born difference model with the redrawn
#    shares. The relational strengths are held fixed. Reported: the mean and the 2.5th and 97.5th percentiles over draws.
#
# Run from a terminal:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_types.R check                 # a few minutes
#   Rscript code/review7/review7_types.R run 1000 30          # about 15 to 20 minutes with 30 workers
# Outputs: Analysis/sensitivity/review7/types_deciles_summary.csv, types_redraws_summary.csv, types_redraws.csv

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

MATS$Y_SG <- rowshares(read_theta(R7$theta, ids))
# ---- 1. deciles -----------------------------------------------------------------------------------------------------------
q <- quantile(pi_, c(0.1, 0.9))
typ_dec <- ifelse(pi_ >= q[2], "E", ifelse(pi_ <= q[1], "N", "M"))
say("Decile types: %d enclave, %d mixed, %d native tracts", sum(typ_dec == "E"), sum(typ_dec == "M"), sum(typ_dec == "N"))
DEC <- add_types(typ_dec, "D_")
FLOW <- list(a = DEC, b = c(DEC, NSg), c = c(DEC, NSg, "COMM"), d = c(DEC, NSg, "COMM", "DINC", "DDENS"),
             e = c(DEC, NSg, "COMM", "DINC", "DDENS", "RACE"))
COLS <- unique(c("Y_SG", unlist(FLOW)))
stats_fun <- function(idx, ab) {
  df <- pairs_df(ab, idx, COLS)
  res <- c()
  for (s in names(FLOW)) {
    b <- safe_ppml(df, "Y_SG", FLOW[[s]], "fo + fd")
    if (!is.null(b)) res <- c(res, psis(b, sprintf("dec_%s_", s), tp = "D_"))
  }
  res["dec_reduction_psi_EN"] <- if (all(c("dec_d_psi_EN", "dec_e_psi_EN") %in% names(res)))
    res[["dec_d_psi_EN"]] - res[["dec_e_psi_EN"]] else NA_real_
  res
}
full <- stats_fun(seq_len(n), all_pairs)
print(round(full, 3))
dfull <- pairs_df(all_pairs, seq_len(n), COLS)
DR <- list()
for (s in names(FLOW)) {
  fit <- tryCatch(ppml_dyad(dfull, "Y_SG", FLOW[[s]]), error = function(e) NULL)
  if (is.null(fit)) next
  DR[[s]] <- rbind(data.frame(statistic = sprintf("dec_%s_psi_EN", s), t(lin(fit, c(D_E2E = 1)))),
                   data.frame(statistic = sprintf("dec_%s_psi_MN", s), t(lin(fit, c(D_M2M = 1)))),
                   data.frame(statistic = sprintf("dec_%s_psi_EM", s), t(lin(fit, c(D_E2E = 1, D_M2M = 1, D_E2M = -1, D_M2E = -1)))))
}
DR <- do.call(rbind, DR)
S <- spatial_bootstrap(stats_fun, full, boot_runs(ra$mode, ra$B), if (ra$mode == "check") 1L else ra$workers,
                       tag = "types_deciles", save_reps = ra$mode == "run")
W <- reshape(S[, c("K", "statistic", "lo", "hi")], idvar = "statistic", timevar = "K", direction = "wide")
OUT <- merge(data.frame(statistic = names(full), estimate = unname(full)),
             setNames(DR[, c("statistic", "se", "lo", "hi")], c("statistic", "dyad_se", "dyad_lo", "dyad_hi")),
             by = "statistic", all.x = TRUE)
OUT <- merge(OUT, W, by = "statistic", all.x = TRUE)
print(OUT, digits = 3)
if (ra$mode == "run") write.csv(OUT, file.path(R7$out, "types_deciles_summary.csv"), row.names = FALSE)

# ---- 2. census redraws ------------------------------------------------------------------------------------------------------
b2 <- read.csv(file.path(R7$project, "Data", "acs", "B05002_acs5_2019_tracts_53033.csv"), colClasses = c(GEOID = "character"))
b2 <- b2[match(ids, b2$GEOID), ]
stopifnot(identical(b2$GEOID, ids))
tot <- as.numeric(b2$B05002_001E); tot_m <- as.numeric(b2$B05002_001M); tot_m[is.na(tot_m)] <- 0
fbe <- as.numeric(b2$B05002_013E); fbe_m <- as.numeric(b2$B05002_013M); fbe_m[is.na(fbe_m)] <- 0
base <- pairs_df(all_pairs, seq_len(n), c("Y_SG", NSg, "COMM", "DINC", "DDENS", "RACE"))
fo <- all_pairs[, 1]; fd <- all_pairs[, 2]
SPEC <- list(b = NSg, c = c(NSg, "COMM"), d = c(NSg, "COMM", "DINC", "DDENS"), e = c(NSg, "COMM", "DINC", "DDENS", "RACE"))
ND <- if (ra$mode == "check") 2L else ra$B
set.seed(2027)
Z1 <- matrix(rnorm(ND * n), ND); Z2 <- matrix(rnorm(ND * n), ND)
one_draw <- function(s) {
  t_ <- pmax(tot + Z1[s, ] * tot_m / 1.645, 1)
  f_ <- pmin(pmax(fbe + Z2[s, ] * fbe_m / 1.645, 0), t_)
  p_ <- f_ / t_
  qq <- quantile(p_, c(0.25, 0.75))
  t2 <- ifelse(p_ > qq[2], "E", ifelse(p_ <= qq[1], "N", "M"))
  df <- base
  for (k in c("E2E", "E2M", "M2E", "M2M")) df[[paste0("R_", k)]] <- (t2[fo] == substr(k, 1, 1) & t2[fd] == substr(k, 3, 3)) * 1
  dpi <- abs(p_[fo] - p_[fd])
  df$DPI2 <- (dpi - mean(dpi)) / sd(dpi)
  R4 <- paste0("R_", c("E2E", "E2M", "M2E", "M2M"))
  out <- c(reclassified = mean(t2 != typ), reclassified_EN = sum((t2 == "E") != (typ == "E")) + sum((t2 == "N") != (typ == "N")))
  for (s in names(SPEC)) {
    b <- safe_ppml(df, "Y_SG", c(R4, SPEC[[s]]), "fo + fd")
    out[paste0("redraw_", s, "_psi_EN")] <- if (is.null(b)) NA_real_ else b[["R_E2E"]]
    out[paste0("redraw_", s, "_psi_MN")] <- if (is.null(b)) NA_real_ else b[["R_M2M"]]
  }
  b <- safe_ppml(df, "Y_SG", c(NSg, "COMM", "DINC", "DDENS", "DPI2"), "fo + fd")
  out["redraw_fbdiff_DPI"] <- if (is.null(b)) NA_real_ else b[["DPI2"]]
  out
}
say("Census redraws: %d draws on %d workers, started %s", ND, if (ra$mode == "check") 1L else ra$workers,
    format(Sys.time(), "%H:%M"))
RD <- do.call(rbind, parallel::mclapply(seq_len(ND), one_draw, mc.cores = if (ra$mode == "check") 1L else ra$workers))
SUMR <- data.frame(statistic = colnames(RD), mean = colMeans(RD, na.rm = TRUE),
                   lo = apply(RD, 2, quantile, 0.025, na.rm = TRUE), hi = apply(RD, 2, quantile, 0.975, na.rm = TRUE),
                   draws = colSums(!is.na(RD)), row.names = NULL)
print(SUMR, digits = 3)
say("Published estimates with the census types: psi_EN 0.48 (b), 0.41 (c), 0.36 (d), 0.18 (e); foreign-born difference -0.059.")
if (ra$mode == "run") {
  write.csv(RD, file.path(R7$out, "types_redraws.csv"), row.names = FALSE)
  write.csv(SUMR, file.path(R7$out, "types_redraws_summary.csv"), row.names = FALSE)
  say("Wrote %s and %s", file.path(R7$out, "types_deciles_summary.csv"), file.path(R7$out, "types_redraws_summary.csv"))
}
