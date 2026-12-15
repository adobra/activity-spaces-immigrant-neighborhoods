# review7_activity.R  (review 7, F6)
# Sizes of individual activity spaces (S2 Table V) and their exposure outside the core (S2 Table U) for the devices whose
# estimated home is checked against their night-time tract:
#   all    every device with an activity space (the paper, 73,145 devices)
#   agree  the devices whose night-time tract is their estimated home tract
#   night  the devices observed at night, with the type, density, and foreign-born share of their night-time tract
# Size model, as in code/activity_space_tract_clustered.py: Poisson regression of the number of 250 m cells at levels
# 50, 55, ..., 95 on the type of home tract, a natural spline in the level and its interactions with the type, and the
# standardized log hours of assigned time and log density of the home tract, with standard errors clustered by home
# tract. Rate ratios of enclave and mixed to native tracts at levels 50, 75, and 95, and the difference between
# enclave and native tracts in the foreign-born share of the places outside the core activity space (cluster-robust).
#
# Run (a few minutes; memory about 4 GB):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_activity.R run
# Inputs (device level, outside Dropbox):
#   ~/safegraph2_data/derived/safegraph_pings/activity_spaces_cpt60.csv.gz
#   ~/safegraph2_data/derived/review7/device_homes.csv.gz          (from review7_prep.py)
# Output (aggregates): Analysis/sensitivity/review7/activity_homes_summary.csv

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))

AS <- read.csv(gzfile(file.path(R7$private, "safegraph_pings", "activity_spaces_cpt60.csv.gz")),
               colClasses = c(dev = "character", home_tract = "character"))   # device ids read as text: exact matching
DH <- read.csv(gzfile(file.path(R7$priv7, "device_homes.csv.gz")),
               colClasses = c(dev = "character", home_tract = "character", night_tract = "character"))
AS <- merge(AS, DH[, c("dev", "night_tract", "agree")], by = "dev", all.x = TRUE)
say("%d devices with activity spaces, %d with a night-time tract, %d whose two tracts agree",
    nrow(AS), sum(!is.na(AS$night_tract) & AS$night_tract != ""), sum(AS$agree == 1, na.rm = TRUE))
tname <- c(E = "enclave", M = "mixed", N = "native")

ns_basis <- function(g, xi = c(50, 65, 80, 95)) {        # the basis of activity_space_tract_clustered.py
  x <- (g - xi[1]) / (xi[4] - xi[1])
  k <- (xi - xi[1]) / (xi[4] - xi[1])
  d <- function(i) (pmax(x - k[i], 0)^3 - pmax(x - k[4], 0)^3) / (k[4] - k[i])
  cbind(x, d(1) - d(3), d(2) - d(3))
}
poisson_cluster <- function(y, X, cl) {
  fit <- glm.fit(X, y, family = poisson(), control = glm.control(epsilon = 1e-10, maxit = 100))
  b <- fit$coefficients
  mu <- as.vector(exp(X %*% b))
  bread <- solve(crossprod(X, X * mu))
  S <- rowsum(X * (y - mu), cl)
  G <- nrow(S)
  list(b = b, V = bread %*% (crossprod(S) * G / (G - 1)) %*% bread)
}
cluster_diff <- function(x, cx, y, cy) {                  # difference of two means over disjoint sets of clusters
  cm <- function(v, cl) {
    m <- mean(v); s <- rowsum(v - m, cl); G <- length(s)
    c(m, sqrt(sum(s^2) * G / (G - 1)) / length(v))
  }
  a <- cm(x, cx); b <- cm(y, cy)
  c(estimate = a[1] - b[1], se = sqrt(a[2]^2 + b[2]^2))
}
LEV <- seq(50, 95, 5)
one_version <- function(D, label) {
  long <- data.frame(home = rep(D$h, each = length(LEV)), type = rep(D$t, each = length(LEV)),
                     hours = rep(D$hours, each = length(LEV)), dens = rep(D$d, each = length(LEV)),
                     gamma = rep(LEV, times = nrow(D)),
                     size = as.vector(t(as.matrix(D[, paste0("s", LEV)]))))
  Bs <- ns_basis(long$gamma)
  enc <- (long$type == "E") * 1; mix <- (long$type == "M") * 1
  lh <- log(long$hours); lh <- (lh - mean(lh)) / sqrt(mean((lh - mean(lh))^2))
  ld <- log(long$dens); ld <- (ld - mean(ld)) / sqrt(mean((ld - mean(ld))^2))
  X <- cbind(1, enc, mix, Bs, enc * Bs, mix * Bs, lh, ld)
  f <- poisson_cluster(long$size, X, long$home)
  k <- ncol(Bs)
  out <- list()
  for (g in c(50, 75, 95)) {
    bb <- ns_basis(g)
    for (tt in c("E", "M")) {
      cvec <- rep(0, ncol(X))
      if (tt == "E") { cvec[2] <- 1; cvec[3 + k + seq_len(k)] <- bb } else { cvec[3] <- 1; cvec[3 + 2 * k + seq_len(k)] <- bb }
      e <- sum(cvec * f$b); se <- sqrt(as.numeric(t(cvec) %*% f$V %*% cvec))
      out[[length(out) + 1]] <- data.frame(version = label, quantity = sprintf("size rate ratio, %s vs native, level %d", tname[[tt]], g),
                                           estimate = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se), devices = nrow(D))
    }
  }
  ok <- !is.na(D$e_away)
  for (tt in c("E", "M")) {
    cd <- cluster_diff(100 * D$e_away[ok & D$t == tt], D$h[ok & D$t == tt], 100 * D$e_away[ok & D$t == "N"], D$h[ok & D$t == "N"])
    out[[length(out) + 1]] <- data.frame(version = label,
                                         quantity = sprintf("outside the core, %s minus native (percentage points)", tname[[tt]]),
                                         estimate = cd[["estimate"]], lo = cd[["estimate"]] - 1.96 * cd[["se"]],
                                         hi = cd[["estimate"]] + 1.96 * cd[["se"]], devices = sum(ok))
  }
  do.call(rbind, out)
}
tt_of <- setNames(trk$type, trk$tract10); dens_of <- setNames(trk$density, trk$tract10)
base <- function(sel, use_night) {
  h <- if (use_night) AS$night_tract[sel] else AS$home_tract[sel]
  D <- AS[sel, ]
  D$h <- h; D$t <- unname(tt_of[h]); D$d <- unname(dens_of[h])
  D[!is.na(D$t), ]
}
R <- rbind(one_version(base(rep(TRUE, nrow(AS)), FALSE), "all"),
           one_version(base(!is.na(AS$agree) & AS$agree == 1, FALSE), "agree"),
           one_version(base(!is.na(AS$night_tract) & AS$night_tract != "", TRUE), "night"))
print(R, digits = 3, row.names = FALSE)
say("The 'all' rows should reproduce S2 Tables U and V (outside the core: enclave minus native 9.1, 95%% CI 8.1 to 10.2).")
write.csv(R, file.path(R7$out, "activity_homes_summary.csv"), row.names = FALSE)
say("Wrote %s", file.path(R7$out, "activity_homes_summary.csv"))
