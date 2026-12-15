# review7_scale.R  (review 7, F8)
# How the county gaps and their ratio depend on the size of the areal units (the modifiable areal unit problem).
# Neighboring tracts are merged into larger units, and the residential gap, the gap over all time, the gap away from home,
# and the gap under a gravity benchmark refitted to the units are recomputed:
#   tracts (397 units, the paper), and k-means units of neighboring tracts with 200 and 100 units (new), and with 80, 40,
#   and 20 units (the clusters of the spatial block bootstrap, S2 Table H).
# The relational strengths of a unit average those of its tracts, weighted by their numbers of devices, which is the
# average over the unit's devices of their shares of time. Time spent in other tracts of the same unit becomes time at
# home. The foreign-born share of a unit is that of its residents. The gravity benchmark of a partition is the PPML model
# of the paper (natural cubic spline in log distance with 4 degrees of freedom, log population and log(1 + jobs) of the
# destination, origin fixed effects), fitted to the units' shares of time away from home, with distances between the
# population-weighted centers of the units. Tract-level and unit-level aggregates only.
#
# Run (a few minutes):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_scale.R run
# Outputs: Analysis/sensitivity/review7/scale_summary.csv; scale_units.csv (the unit of every tract in each partition)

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

th <- read_theta(R7$theta, ids)
Th <- rowshares(th)
dev <- trk$devices
xk <- trk$lon * cos(47.5 * pi / 180) * 111.32
yk <- trk$lat * 110.57
set.seed(7)
km <- function(K) kmeans(cbind(xk, yk), centers = K, nstart = 100, iter.max = 100)$cluster
PART <- list(tracts = seq_len(n), k200 = km(200), k100 = km(100), k80 = trk$k80 + 1, k40 = trk$k40 + 1, k20 = trk$k20 + 1)

gap_u <- function(E, f, nb) 100 * (sum(f * E) / sum(f) - sum(nb * E) / sum(nb))
bench_gap <- function(A, D, popU, jobsU, piU, fU, nbU) {
  G <- nrow(A)
  off <- matrix(TRUE, G, G); diag(off) <- FALSE
  pr <- which(off, arr.ind = TRUE)
  ld <- log(pmax(D[pr], 0.1))
  B <- splines::ns(ld, df = 4)
  df <- data.frame(fo = pr[, 1], y = A[pr], ns1 = B[, 1], ns2 = B[, 2], ns3 = B[, 3], ns4 = B[, 4],
                   lpop = log(popU[pr[, 2]]), ljobs = log1p(jobsU[pr[, 2]]))
  m <- fepois(y ~ ns1 + ns2 + ns3 + ns4 + lpop + ljobs | fo, data = df, glm.iter = 100, notes = FALSE)
  b <- coef(m)
  eta <- as.vector(as.matrix(df[, names(b)]) %*% b)
  E <- matrix(-Inf, G, G); E[pr] <- eta
  E <- E - apply(E, 1, max)
  Q <- exp(E); Q[!off] <- 0
  Q <- Q / rowSums(Q)
  c(gap_bench = gap_u(as.vector(Q %*% piU), fU, nbU))
}
rows <- list()
for (nm in names(PART)) {
  U <- PART[[nm]]
  G <- max(U)
  stopifnot(length(unique(U)) == G)
  Mm <- outer(U, seq_len(G), "==") * 1                       # n x G membership
  popU <- as.vector(crossprod(Mm, pop)); fU <- as.vector(crossprod(Mm, fbn)); nbU <- popU - fU
  piU <- fU / popU
  devU <- as.vector(crossprod(Mm, dev))
  ThU <- (t(Mm) %*% (Th * dev)) / devU                       # device-weighted average of the tracts' rows (G x n)
  ThU <- ThU %*% Mm                                          # G x G
  A <- ThU; diag(A) <- 0; A <- A / rowSums(A)
  if (nm == "tracts") {
    D <- DIST                                                # distances between tract centers, as in the paper
  } else {
    lonU <- as.vector(crossprod(Mm, pop * trk$lon)) / popU
    latU <- as.vector(crossprod(Mm, pop * trk$lat)) / popU
    D <- sqrt(outer(lonU, lonU, "-")^2 * (cos(47.5 * pi / 180) * 111.32)^2 + outer(latU, latU, "-")^2 * 110.57^2)
  }
  jobsU <- as.vector(crossprod(Mm, trk$jobs))
  res <- gap_u(piU, fU, nbU)
  act <- gap_u(as.vector(ThU %*% piU), fU, nbU)
  away <- gap_u(as.vector(A %*% piU), fU, nbU)
  bg <- tryCatch(bench_gap(A, D, popU, jobsU, piU, fU, nbU), error = function(e) c(gap_bench = NA_real_))
  rows[[nm]] <- data.frame(partition = nm, units = G, tracts_per_unit = n / G, time_at_home = mean(diag(ThU)),
                           gap_residence = res, gap_all_time = act, gap_away = away,
                           ratio_away_to_residence = away / res, ratio_all_time_to_residence = act / res,
                           gap_gravity_benchmark = bg[["gap_bench"]], excess = away - bg[["gap_bench"]],
                           excess_to_residence = (away - bg[["gap_bench"]]) / res, stringsAsFactors = FALSE)
}
R <- do.call(rbind, rows)
print(R, digits = 3, row.names = FALSE)
say("The tract row should reproduce the paper: residential gap 7.24, all time 4.13, away 1.86, gravity benchmark 1.41.")
write.csv(R, file.path(R7$out, "scale_summary.csv"), row.names = FALSE)
write.csv(data.frame(tract10 = ids, PART[-1]), file.path(R7$out, "scale_units.csv"), row.names = FALSE)
say("Wrote %s", file.path(R7$out, "scale_summary.csv"))
