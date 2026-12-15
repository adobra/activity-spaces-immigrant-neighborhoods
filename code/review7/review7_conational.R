# review7_conational.R  (review 7, F10)
# Co-national isolation of the 15 most common countries of birth (S2 Table T), corrected for the sampling error of the
# ACS estimates by country of birth (table B05006, with its margins of error).
#
# With p_j the share of tract j's residents born in a country, the isolation by residence is sum_j N_j p_j / sum_j N_j,
# where N_j = P_j p_j is the number born there and P_j the population. Sampling error inflates it: E[p^2] = p^2 + v, with v
# the sampling variance of the share. The correction subtracts sum_j P_j v_j / sum_j N_j, as the paper does for the
# residential gap (subtracting the sampling variance of the shares from their variance across tracts). Over the activity
# space with the home tract included, the same bias enters through the share of time in the home tract, theta_jj, and the
# correction is sum_j P_j theta_jj v_j / sum_j N_j. Away from home there is no such bias, because the shares of different
# tracts are estimated independently. The variance of a share follows the ACS formula for a proportion,
# v = (se_N^2 - p^2 se_P^2) / P^2 (the formula for a ratio when this is negative), with se = MOE / 1.645.
# As a check that does not rely on this formula, a parametric bootstrap redraws every tract's count of people born in the
# country from a normal distribution with its standard error (truncated at zero), 1,000 times, and gives the bias of the
# isolation measures as the mean of the redraws minus the published value.
#
# Run (about a minute):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_conational.R run
# Output: Analysis/sensitivity/review7/conational_corrected.csv (one row per country)

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))
need(c("splines", "fixest"))
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)

acs <- function(tab) {
  a <- read.csv(file.path(R7$project, "Data", "acs", sprintf("%s_acs5_2019_tracts_53033.csv", tab)),
                colClasses = c(GEOID = "character"), check.names = FALSE)
  a[match(ids, a$GEOID), ]
}
b2 <- acs("B05002"); b6 <- acs("B05006")
stopifnot(identical(b2$GEOID, ids), identical(b6$GEOID, ids))
P <- as.numeric(b2$B05002_001E); seP <- as.numeric(b2$B05002_001M) / 1.645
seP[is.na(seP)] <- 0
stopifnot(max(abs(P - pop)) == 0)

# the 15 most common countries of birth, chosen as in code/exposure_measures.py
lab <- read.csv(file.path(R7$project, "Data", "acs", "B05006_acs5_2019_tracts_53033_labels.csv"), stringsAsFactors = FALSE)
lab <- lab[grepl("E$", lab$variable), ]
leaf <- sub(":$", "", vapply(strsplit(lab$label, "!!", fixed = TRUE), function(x) x[length(x)], ""))
names(leaf) <- lab$variable
skip <- c("Other", "n.e.c", "Europe", "Asia", "Africa", "America", "Caribbean", "Oceania", "China", "United Kingdom, excl",
          "England", "Scotland", "Azores")
keep <- names(leaf) != "B05006_001E" & !vapply(leaf, function(s) any(vapply(skip, function(k) grepl(k, s, fixed = TRUE), TRUE)), TRUE)
cand <- leaf[keep]
cand[["B05006_050E"]] <- "China (excl. Hong Kong and Taiwan)"
tot <- sapply(names(cand), function(v) sum(as.numeric(b6[[v]]), na.rm = TRUE))
top <- names(sort(tot, decreasing = TRUE))[1:15]

# relational strengths and the gravity benchmark of the paper
th <- read_theta(R7$theta, ids)
Th <- rowshares(th)                       # time in the county's populated tracts sums to one
A <- away_shares(Th)
MATS$A_SG <- A
b <- fit_for_prediction(pairs_df(all_pairs, seq_len(n), c("A_SG", NSg, "LPOP", "LJOBS")), "A_SG",
                        c(NSg, "LPOP", "LJOBS"), "fo", "grav")
Q <- predict_shares(b, c(NSg, "LPOP", "LJOBS"))
home <- diag(Th)

iso <- function(N, p) {
  c(res = sum(N * p) / sum(N), act = sum(N * as.vector(Th %*% p)) / sum(N),
    away = sum(N * as.vector(A %*% p)) / sum(N), bench = sum(N * as.vector(Q %*% p)) / sum(N))
}
set.seed(2029)
rows <- list()
for (v in top) {
  N <- as.numeric(b6[[v]]); N[is.na(N)] <- 0
  seN <- as.numeric(b6[[sub("E$", "M", v)]]) / 1.645; seN[is.na(seN)] <- 0
  p <- N / P
  vv <- (seN^2 - p^2 * seP^2) / P^2
  vv <- ifelse(vv > 0, vv, (seN^2 + p^2 * seP^2) / P^2)
  share <- sum(N) / sum(P)
  I <- iso(N, p)
  corr_res <- sum(P * vv) / sum(N)
  corr_act <- sum(P * home * vv) / sum(N)
  pos <- N > 0                            # the same correction from the tracts with people born there only
  corr_res_pos <- sum((P * vv)[pos]) / sum(N)
  corr_act_pos <- sum((P * home * vv)[pos]) / sum(N)
  sims <- replicate(1000, {
    Ns <- pmax(N + rnorm(n) * seN, 0)
    iso(Ns, Ns / P)
  })
  bias <- rowMeans(sims) - I
  rows[[v]] <- data.frame(
    country = cand[[v]], variable = v, residents = sum(N), county_share = share,
    residence = I[["res"]] / share, residence_corrected = (I[["res"]] - corr_res) / share,
    residence_corrected_nonzero = (I[["res"]] - corr_res_pos) / share,
    residence_bootstrap_corrected = (I[["res"]] - bias[["res"]]) / share,
    activity = I[["act"]] / share, activity_corrected = (I[["act"]] - corr_act) / share,
    activity_corrected_nonzero = (I[["act"]] - corr_act_pos) / share,
    activity_bootstrap_corrected = (I[["act"]] - bias[["act"]]) / share,
    away = I[["away"]] / share, away_bootstrap_corrected = (I[["away"]] - bias[["away"]]) / share,
    benchmark = I[["bench"]] / share,
    fall_residence_to_activity = I[["act"]] / I[["res"]],
    fall_corrected = (I[["act"]] - corr_act) / (I[["res"]] - corr_res),
    median_moe_relative = median((seN * 1.645 / pmax(N, 1))[N > 0]),
    stringsAsFactors = FALSE)
}
R <- do.call(rbind, rows)
R <- R[order(-R$residence), ]
print(R[, c("country", "residents", "residence", "residence_corrected", "residence_bootstrap_corrected", "activity",
            "activity_corrected", "away", "benchmark")], digits = 3, row.names = FALSE)
write.csv(R, file.path(R7$out, "conational_corrected.csv"), row.names = FALSE)
say("Wrote %s. Compare the uncorrected columns with S2 Table T (residence: 1.7 Canada to 14.1 Somalia).",
    file.path(R7$out, "conational_corrected.csv"))
