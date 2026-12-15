# review7_coverage.R  (review 7, F7)
# Does device coverage fall with the foreign-born share of a tract once other tract characteristics are held fixed?
# Strong under-representation of immigrants among device owners would make coverage (devices used in the analyses per
# 1,000 residents) fall with the foreign-born share. Regressions of log coverage on the foreign-born share (per 10
# percentage points):
#   m1  alone
#   m2  with log median household income, log population density, and log land area
#   m3  m2 plus the non-Hispanic White share (per 10 points; it correlates at -0.82 with the foreign-born share)
# Heteroskedasticity-robust (HC1) 95% confidence intervals, and spatial-bootstrap 95% intervals with the clusters of
# S2 Table H (K = 40, with 20 and 80 as checks), as in review5_tract.R. Tract-level data only.
#
# Run from a terminal (a few seconds for check, about a minute for run):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_coverage.R check
#   Rscript code/review7/review7_coverage.R run 1000 8
# Output: Analysis/sensitivity/review7/coverage_summary.csv

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))
need(c("splines", "parallel", "fixest"))
ra <- run_args(1000L, 8L)

cov <- 1000 * trk$devices / trk$pop
ly <- log(cov)
XS <- list(
  m1 = cbind(fb10 = 10 * trk$pi),
  m2 = cbind(fb10 = 10 * trk$pi, lmhi = log(trk$mhi), ldens = log(trk$density), lland = log(trk$land_km2)),
  m3 = cbind(fb10 = 10 * trk$pi, lmhi = log(trk$mhi), ldens = log(trk$density), lland = log(trk$land_km2),
             nhw10 = 10 * trk$nhw_share))
ols_hc1 <- function(y, X) {
  X1 <- cbind("(Intercept)" = 1, X)
  XtXi <- solve(crossprod(X1))
  b <- as.vector(XtXi %*% crossprod(X1, y))
  e <- as.vector(y - X1 %*% b)
  nn <- nrow(X1); k <- ncol(X1)
  V <- XtXi %*% crossprod(X1 * e) %*% XtXi * nn / (nn - k)
  list(b = setNames(b, colnames(X1)), se = setNames(sqrt(diag(V)), colnames(X1)))
}
stats_fun <- function(idx, ab) {
  out <- c()
  for (m in names(XS)) {
    X <- XS[[m]][idx, , drop = FALSE]
    b <- qr.coef(qr(cbind(1, X)), ly[idx])[-1]
    out[paste(m, colnames(X), sep = "_")] <- b
  }
  out["spearman_fb_coverage"] <- cor(trk$pi[idx], cov[idx], method = "spearman")
  out
}
full <- stats_fun(seq_len(n), NULL)
hc <- do.call(rbind, lapply(names(XS), function(m) {
  f <- ols_hc1(ly, XS[[m]])
  data.frame(model = m, term = names(f$b)[-1], estimate = f$b[-1], hc1_lo = f$b[-1] - 1.96 * f$se[-1],
             hc1_hi = f$b[-1] + 1.96 * f$se[-1], row.names = NULL)
}))
hc$statistic <- paste(hc$model, hc$term, sep = "_")
print(hc, digits = 3)
say("Spearman rank correlation of the foreign-born share and coverage: %.3f (S2 Appendix reports 0.16)",
    full[["spearman_fb_coverage"]])
say("Median coverage by type: %s", paste(sprintf("%s %.1f", c("E", "M", "N"),
                                                 sapply(c("E", "M", "N"), function(g) median(cov[typ == g]))), collapse = ", "))
S <- spatial_bootstrap(stats_fun, full, boot_runs(ra$mode, ra$B), if (ra$mode == "check") 1L else ra$workers,
                       tag = "coverage", save_reps = FALSE)
W <- reshape(S[, c("K", "statistic", "lo", "hi")], idvar = "statistic", timevar = "K", direction = "wide")
OUTT <- merge(hc[, c("statistic", "model", "term", "estimate", "hc1_lo", "hc1_hi")], W, by = "statistic", all = TRUE)
OUTT$estimate[OUTT$statistic == "spearman_fb_coverage"] <- full[["spearman_fb_coverage"]]
if (ra$mode == "run") {
  write.csv(OUTT, file.path(R7$out, "coverage_summary.csv"), row.names = FALSE)
  say("Wrote %s", file.path(R7$out, "coverage_summary.csv"))
} else print(OUTT, digits = 3)
