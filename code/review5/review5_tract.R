# review5_tract.R
# Gravity models of the flows, benchmarks of geography, and spatial block bootstrap intervals asked for by review 5.
#
# What it computes, on the full data and in every bootstrap replicate:
#   * Gravity models of the flows (PPML with origin and destination fixed effects), specifications (a) to (g) of
#     S2 Table A, for SafeGraph and for Neighborhood Patterns Plus: log odds ratios psi_EN, psi_MN, psi_EM, the cyclic
#     asymmetry, and the coefficients of the foreign-born difference and the racial and ethnic dissimilarity.
#   * Variants of specification (b) and (c): distances between centers of population, with the Lake Washington and
#     Vashon ferry indicators (S2 Table R); a pair-level transit term (product of the transit service at the two ends);
#     pairs within 15 km (S2 Table M); interactions of the pair types with pairs more than 15 km apart; Eastside and other
#     enclave tracts as separate types (S2 Table M), with straight-line and with population-center distances.
#   * Benchmarks for time away from home, refitted in every replicate: the three gravity benchmarks of the paper, the
#     gravity benchmark with commuting, with racial and ethnic dissimilarity, and with both, with population-center
#     distances and the lake and ferry indicators, and with a distance decay that differs by the density tercile of the
#     origin; the margin-preserving benchmark (straight-line and population-center distances); the gravity and
#     margin-preserving benchmarks of the second source. For each: county gap, excess, departures by type, the
#     observed-to-benchmark ratios of S2 Table D, departures by income quartile, the Eastside departure, the income
#     gradient of the departures of enclave tracts, the excess over interior origins, and the 20% shortfall.
#   * The out-degree difference between enclave and native tracts with land area held fixed (and with coverage).
# Intervals: spatial block bootstrap. The tracts are grouped into K clusters of neighboring tracts (k-means on their
# coordinates, as in S2 Table Q, K = 40, with 20 and 80 as checks). Each replicate draws K clusters with replacement;
# models of the flows are refitted on all pairs of distinct tracts among the copies, with a fixed effect for every copy;
# benchmarks are refitted on those pairs and predicted for the drawn origins over all destinations; tract measures are
# averaged over the drawn tracts.
#
# Run from a terminal, in the repository folder:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review5/review5_tract.R check            # a few minutes: full data, comparison with the paper, 2 replicates
#   Rscript code/review5/review5_tract.R run 1000 20      # B = 1000 replicates for K = 40 (B/2 for K = 20 and 80), 20 workers
# Needs the fixest package:  install.packages("fixest")    (splines and parallel come with R)
#
# Inputs
#   ~/safegraph2_data/derived/ame/theta_397.csv                              SafeGraph relational strengths
#   ~/safegraph2_data/dewey/derived/np_kc_od_tract2010_2019_total.csv        Neighborhood Patterns Plus flows
#   Analysis/sensitivity/review5/inputs/tracts_review5.csv, dyads_review5.csv.gz         public covariates and clusters
# Outputs (tract-level and tract-pair summaries only), in Analysis/sensitivity/review5/
#   tract_full.csv            every statistic on the full data, with the published value where there is one
#   tract_boot_K40.csv, ...   the bootstrap replicates
#   tract_summary.csv         estimate, standard error, and 95% percentile interval for K = 20, 40, 80
#   tract_run_info.txt

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  theta   = Sys.getenv("R5_THETA", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")),
                                         "derived", "ame", "theta_397.csv")),
  np_od   = Sys.getenv("R5_NPOD", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")),
                                        "dewey", "derived", "np_kc_od_tract2010_2019_total.csv")),
  seed    = 7
)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "check"
if (!mode %in% c("check", "run")) stop("Use: check, or run B WORKERS", call. = FALSE)
B <- if (length(args) >= 2) as.integer(args[2]) else 1000L
WORKERS <- if (length(args) >= 3) as.integer(args[3]) else 20L
for (p in c("fixest", "splines", "parallel")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the ", p, " package first: install.packages(\"", p, "\")", call. = FALSE)
}
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)
setFixest_notes(FALSE)
P <- CONFIG$project
OUT <- file.path(P, "Analysis", "sensitivity", "review5")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

# ---- data ---------------------------------------------------------------------------------------------------------------
trk <- read.csv(file.path(OUT, "inputs", "tracts_review5.csv"),
                colClasses = c(tract10 = "character", type = "character", income_q = "character"))
ids <- trk$tract10
n <- length(ids)
raw <- read.csv(CONFIG$theta, check.names = FALSE, colClasses = "character")
th <- matrix(as.numeric(as.matrix(raw[, -1])), nrow(raw), dimnames = list(raw[[1]], colnames(raw)[-1]))
th <- th[ids, ids]
Th <- th / rowSums(th)                                    # shares of each tract's time (home tract included)
offd <- row(Th) != col(Th)
away_shares <- function(M) { M[!offd] <- 0; M / rowSums(M) }
A_sg <- away_shares(Th)                                   # shares of time away from home
od <- read.csv(CONFIG$np_od, colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
od <- od[od$home_tract10 %in% ids & od$dest_tract10 %in% ids, ]
V <- matrix(0, n, n, dimnames = list(ids, ids))
V[cbind(match(od$home_tract10, ids), match(od$dest_tract10, ids))] <- od$visitors
VN <- V / rowSums(V)                                       # second source, home tract included
A_np <- away_shares(VN)

dyr <- read.csv(file.path(OUT, "inputs", "dyads_review5.csv.gz"),
                colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
kk <- cbind(match(dyr$home_tract10, ids), match(dyr$dest_tract10, ids))
stopifnot(!anyNA(kk), nrow(kk) == n * (n - 1))
pm <- function(v) { M <- matrix(0, n, n); M[kk] <- v; M }
DIST <- pm(dyr$dist_km); DISTPC <- pm(dyr$dist_pc_km)

typ <- trk$type
pi_ <- trk$pi; pop <- trk$pop; fbn <- trk$fb; nbn <- pop - fbn
east <- trk$eastside == 1
interior <- trk$interior == 1
lmhi <- log(trk$mhi)
zs <- function(x) (x - mean(x)) / sd(x)
zd <- function(M) { v <- M[offd]; Z <- (M - mean(v)) / sd(v); Z[!offd] <- 0; Z }

MATS <- list(Y_SG = Th, Y_NP = VN, A_SG = A_sg, A_NP = A_np)
spline_mats <- function(D, mask, prefix) {
  b <- splines::ns(log(D[mask]), df = 4)
  for (j in 1:4) { M <- matrix(0, n, n); M[mask] <- b[, j]; MATS[[paste0(prefix, j)]] <<- M }
}
spline_mats(DIST, offd, "NS")
spline_mats(DISTPC, offd, "NSPC")
spline_mats(DIST, offd & DIST <= 15, "NS15")
MATS$LAKE <- pm(dyr$lake); MATS$FERRY <- pm(dyr$ferry)
MATS$COMM <- zd(log1p(pm(dyr$commuters)))
MATS$DINC <- zd(pm(dyr$dinc)); MATS$DDENS <- zd(pm(dyr$ddens))
MATS$RACE <- zd(pm(dyr$race_diss)); MATS$DPI <- zd(pm(dyr$dpi))
zt <- zs(log1p(trk$transit_freq))
MATS$TPROD <- zd(outer(zt, zt))
MATS$LPOP <- matrix(log(pop), n, n, byrow = TRUE)
MATS$LJOBS <- matrix(log1p(trk$jobs), n, n, byrow = TRUE)
INTER <- c("E2E", "E2M", "M2E", "M2M")
for (k in INTER) { M <- outer(typ == substr(k, 1, 1), typ == substr(k, 3, 3)) * 1; M[!offd] <- 0; MATS[[k]] <- M }
FAR <- (DIST > 15) * 1
INTERF <- paste0(INTER, "_F")
for (k in INTER) MATS[[paste0(k, "_F")]] <- MATS[[k]] * FAR
t4 <- ifelse(typ == "E" & east, "X", typ)                  # X: Eastside enclave tracts
INTER9 <- as.vector(outer(c("X", "E", "M"), c("X", "E", "M"), function(a, b) paste0("S_", a, "2", b)))
for (k in INTER9) { M <- outer(t4 == substr(k, 3, 3), t4 == substr(k, 5, 5)) * 1; M[!offd] <- 0; MATS[[k]] <- M }
ld_dens <- log(trk$density)
terc <- cut(ld_dens, quantile(ld_dens, c(0, 1 / 3, 2 / 3, 1)), include.lowest = TRUE, labels = FALSE)
DECAY <- character(0)
for (t in 1:3) for (j in 1:4) {
  nm <- sprintf("T%d_NS%d", t, j)
  MATS[[nm]] <- MATS[[paste0("NS", j)]] * matrix(terc == t, n, n)
  DECAY <- c(DECAY, nm)
}
NSg <- paste0("NS", 1:4); NSpc <- paste0("NSPC", 1:4); NS15 <- paste0("NS15", 1:4)
DT <- lapply(c(E = "E", M = "M", N = "N"), function(g) matrix(typ == g, n, n, byrow = TRUE) * offd)
FAR20 <- (DIST >= 20) * offd

# ---- specifications -------------------------------------------------------------------------------------------------------
FLOW_SPECS <- list(
  a = INTER, b = c(INTER, NSg), c = c(INTER, NSg, "COMM"), d = c(INTER, NSg, "COMM", "DINC", "DDENS"),
  e = c(INTER, NSg, "COMM", "DINC", "DDENS", "RACE"),
  f = c(NSg, "COMM", "DINC", "DDENS", "DPI"), g = c(NSg, "COMM", "DINC", "DDENS", "DPI", "RACE"))
SG_EXTRA <- list(
  b_pc = c(INTER, NSpc), b_pclf = c(INTER, NSpc, "LAKE", "FERRY"), c_pclf = c(INTER, NSpc, "LAKE", "FERRY", "COMM"),
  c_tr = c(INTER, NSg, "COMM", "TPROD"), d_tr = c(INTER, NSg, "COMM", "DINC", "DDENS", "TPROD"),
  c_far = c(INTER, INTERF, NSg, "COMM"), c_east = c(INTER9, NSg, "COMM"),
  c_east_pclf = c(INTER9, NSpc, "LAKE", "FERRY", "COMM"))
BENCH_SPECS <- list(
  grav = c(NSg, "LPOP", "LJOBS"), nojobs = c(NSg, "LPOP"), dist = NSg,
  comm = c(NSg, "LPOP", "LJOBS", "COMM"), race = c(NSg, "LPOP", "LJOBS", "RACE"),
  commrace = c(NSg, "LPOP", "LJOBS", "COMM", "RACE"), pclf = c(NSpc, "LPOP", "LJOBS", "LAKE", "FERRY"),
  decay = c(DECAY, "LPOP", "LJOBS"))

# ---- model fitting ------------------------------------------------------------------------------------------------------------
pairs_df <- function(ab, idx, cols) {
  ia <- idx[ab[, 1]]; ib <- idx[ab[, 2]]
  df <- data.frame(fo = ab[, 1], fd = ab[, 2])
  k2 <- cbind(ia, ib)
  for (nm in cols) df[[nm]] <- MATS[[nm]][k2]
  df
}
# A covariate that does not vary among the pairs of a replicate is not identified and is left out of the fit: for example
# the ferry indicator when the cluster that holds Vashon Island is not drawn. Its coefficient is returned as NA, and so is
# the coefficient of any covariate that fixest drops as collinear.
ppml <- function(df, y, x, fe) {
  keep <- x[vapply(x, function(v) { u <- df[[v]]; any(u != u[1]) }, logical(1))]
  if (!length(keep)) stop("no covariate varies")
  f <- as.formula(paste(y, "~", paste(keep, collapse = " + "), "|", fe))
  m <- fepois(f, data = df, glm.iter = 100)
  b <- setNames(rep(NA_real_, length(x)), x)
  cb <- coef(m)
  cb <- cb[names(cb) %in% x]
  b[names(cb)] <- cb
  b
}
safe_ppml <- function(...) tryCatch(ppml(...), error = function(e) NULL)
# Fits used for predictions over all destinations. A coefficient that a replicate cannot identify (in practice only the
# ferry indicator) takes its full-data value, which the full-data run stores in FULLB.
FULLB <- list()
STORE <- FALSE
fit_for_prediction <- function(df, y, x, fe, key) {
  b <- safe_ppml(df, y, x, fe)
  if (is.null(b)) return(NULL)
  if (STORE) FULLB[[key]] <<- b
  miss <- is.na(b)
  if (any(miss)) {
    if (is.null(FULLB[[key]])) return(NULL)
    b[miss] <- FULLB[[key]][names(b)[miss]]
  }
  if (anyNA(b)) return(NULL)
  b
}
psis <- function(b, pre) {
  r <- c(b[["E2E"]], b[["M2M"]], b[["E2E"]] + b[["M2M"]] - b[["E2M"]] - b[["M2E"]], (b[["E2M"]] - b[["M2E"]]) / 6)
  setNames(r, paste0(pre, c("psi_EN", "psi_MN", "psi_EM", "cyclic")))
}
ipf <- function(W0, R, C, maxit = 5000, tol = 1e-12) {
  a <- rep(1, nrow(W0)); bb <- rep(1, ncol(W0))
  for (it in seq_len(maxit)) {
    rs <- as.vector(W0 %*% bb) * a
    a <- a * ifelse(rs > 0, R / rs, 1)
    cs <- as.vector(crossprod(W0, a)) * bb
    bb <- bb * ifelse(cs > 0, C / cs, 1)
    if (max(abs(as.vector(W0 %*% bb) * a - R)) < tol) break
  }
  W0 * outer(a, bb)
}
predict_shares <- function(b, x) {
  Eta <- matrix(0, n, n)
  for (nm in x) Eta <- Eta + b[[nm]] * MATS[[nm]]
  Eta <- Eta - apply(Eta, 1, max)
  Q <- exp(Eta); Q[!offd] <- 0
  Q / rowSums(Q)
}
obs <- list(SG = as.vector(A_sg %*% pi_), NP = as.vector(A_np %*% pi_))
margins <- list(SG = list(R = rowSums(Th * offd), C = colSums(Th * offd)), NP = list(R = rowSums(VN * offd), C = colSums(VN * offd)))

gap <- function(E, idx) {
  f <- fbn[idx]; nb <- nbn[idx]; e <- E[idx]
  100 * (sum(f * e) / sum(f) - sum(nb * e) / sum(nb))
}
mean_if <- function(v, m) if (any(m)) mean(v[m]) else NA_real_
slope_fit <- function(y, X) {
  ok <- stats::complete.cases(cbind(y, X))
  if (sum(ok) <= ncol(X) + 1) return(rep(NA_real_, ncol(X) + 1))
  as.vector(stats::lm.fit(cbind(1, X[ok, , drop = FALSE]), y[ok])$coefficients)
}

# all statistics for a set of drawn tracts (idx, with repeats for copies) and the pairs between distinct copies (ab)
stats_for <- function(idx, ab) {
  res <- c()
  need <- unique(c("Y_SG", "Y_NP", "A_SG", "A_NP", unlist(FLOW_SPECS), unlist(SG_EXTRA), unlist(BENCH_SPECS), NS15))
  df <- pairs_df(ab, idx, need)
  dist <- DIST[cbind(idx[ab[, 1]], idx[ab[, 2]])]
  for (src in c("SG", "NP")) {
    for (s in names(FLOW_SPECS)) {
      x <- FLOW_SPECS[[s]]
      b <- safe_ppml(df, paste0("Y_", src), x, "fo + fd")
      if (is.null(b)) next
      pre <- sprintf("%s_%s_", tolower(src), s)
      if ("E2E" %in% x) res <- c(res, psis(b, pre))
      for (cv in intersect(c("COMM", "DINC", "DDENS", "RACE", "DPI"), x)) res[paste0(pre, cv)] <- b[[cv]]
      if (all(c("RACE", "DPI") %in% x)) res[paste0(pre, "RACE_plus_DPI")] <- b[["RACE"]] + b[["DPI"]]
    }
  }
  for (s in names(SG_EXTRA)) {
    x <- SG_EXTRA[[s]]
    b <- safe_ppml(df, "Y_SG", x, "fo + fd")
    if (is.null(b)) next
    pre <- sprintf("sg_%s_", s)
    if (s == "c_east" || s == "c_east_pclf") {
      res[paste0(pre, "psi_XN")] <- b[["S_X2X"]]
      res[paste0(pre, "psi_EN_other")] <- b[["S_E2E"]]
      res[paste0(pre, "X_minus_other")] <- b[["S_X2X"]] - b[["S_E2E"]]
    } else {
      res <- c(res, psis(b, pre))
      if (s == "c_far") res[paste0(pre, "psi_EN_far_minus_near")] <- b[["E2E_F"]]
      if (s %in% c("c_tr", "d_tr")) res[paste0(pre, "TPROD")] <- b[["TPROD"]]
      if (s %in% c("b_pclf", "c_pclf")) { res[paste0(pre, "LAKE")] <- b[["LAKE"]]; res[paste0(pre, "FERRY")] <- b[["FERRY"]] }
    }
  }
  near <- dist <= 15
  b <- safe_ppml(df[near, ], "Y_SG", c(INTER, NS15, "COMM"), "fo + fd")
  if (!is.null(b)) res <- c(res, psis(b, "sg_c15_"))

  # benchmarks for time away from home
  tE <- typ[idx]
  BEN <- list()
  for (s in names(BENCH_SPECS)) {
    b <- fit_for_prediction(df, "A_SG", BENCH_SPECS[[s]], "fo", paste0("bench_SG_", s))
    if (!is.null(b)) BEN[[s]] <- predict_shares(b, BENCH_SPECS[[s]])
  }
  bnp <- fit_for_prediction(df, "A_NP", BENCH_SPECS$grav, "fo", "bench_NP_grav")
  BEN_NP <- if (is.null(bnp)) NULL else predict_shares(bnp, BENCH_SPECS$grav)
  mp <- function(src, spl, extra = character(0)) {
    b <- fit_for_prediction(df, paste0("Y_", src), c(INTER, spl, extra), "fo + fd",
                            paste("mp", src, spl[1], paste(extra, collapse = "_"), sep = "_"))
    if (is.null(b)) return(NULL)
    Eta <- matrix(0, n, n)
    for (nm in c(spl, extra)) Eta <- Eta + b[[nm]] * MATS[[nm]]
    W0 <- exp(Eta - max(Eta[offd])); W0[!offd] <- 0
    W <- ipf(W0, margins[[src]]$R, margins[[src]]$C)
    W / rowSums(W)
  }
  BEN$mp <- mp("SG", NSg)
  BEN$mppclf <- mp("SG", NSpc, c("LAKE", "FERRY"))
  MP_NP <- mp("NP", NSg)

  o_sg <- obs$SG
  res["gap_obs"] <- gap(o_sg, idx)
  res["EN_obs"] <- 100 * (mean_if(o_sg[idx], tE == "E") - mean_if(o_sg[idx], tE == "N"))
  qv <- trk$income_q[idx]
  for (s in names(BEN)) {
    Eb <- as.vector(BEN[[s]] %*% pi_)
    dep <- 100 * (o_sg - Eb)
    res[paste0("gap_", s)] <- gap(Eb, idx)
    res[paste0("excess_", s)] <- res[["gap_obs"]] - res[[paste0("gap_", s)]]
    for (g in c("E", "M", "N")) res[sprintf("dep_%s_%s", s, g)] <- mean_if(dep[idx], tE == g)
    res[paste0("dep_", s, "_E_minus_N")] <- res[[sprintf("dep_%s_E", s)]] - res[[sprintf("dep_%s_N", s)]]
    if (s %in% c("grav", "nojobs", "mp", "pclf", "mppclf")) {
      for (g in c("E", "N")) for (qq in c("Q1", "Q2", "Q3", "Q4")) {
        res[sprintf("qdep_%s_%s_%s", s, g, qq)] <- mean_if(dep[idx], tE == g & qv == qq)
      }
      res[paste0("eastdep_", s)] <- mean_if(dep[idx], tE == "E" & east[idx])
      res[paste0("otherdep_", s)] <- mean_if(dep[idx], tE == "E" & !east[idx])
      me <- tE == "E"
      cf <- slope_fit(dep[idx][me], cbind(lmhi[idx][me], east[idx][me] * 1, lmhi[idx][me] * east[idx][me]))
      res[paste0("incslope_other_", s)] <- cf[2]
      res[paste0("incslope_east_", s)] <- cf[2] + cf[4]
      inn <- interior[idx]
      res[paste0("excess_interior_", s)] <- gap(o_sg, idx[inn]) - gap(Eb, idx[inn])
    }
    if (s %in% c("grav", "nojobs", "mp")) {
      for (u in c("E", "N")) for (v in c("E", "N")) {
        ob <- rowSums(A_sg * DT[[v]]); be <- rowSums(BEN[[s]] * DT[[v]])
        res[sprintf("ratio_%s_%s2%s", s, u, v)] <- mean_if(ob[idx], tE == u) / mean_if(be[idx], tE == u)
      }
      res[paste0("shortfall_", s)] <- 100 * (res[[sprintf("ratio_%s_N2E", s)]] - 1)
    }
    if (s %in% c("grav", "decay")) {
      ob20 <- rowSums(A_sg * FAR20); be20 <- rowSums(BEN[[s]] * FAR20)
      for (g in c("E", "N")) {
        res[sprintf("far20_obs_%s", g)] <- 100 * mean_if(ob20[idx], tE == g)
        res[sprintf("far20_%s_%s", s, g)] <- 100 * mean_if(be20[idx], tE == g)
      }
    }
  }
  o_np <- obs$NP
  res["np_gap_obs"] <- gap(o_np, idx)
  for (nm in c("grav", "mp")) {
    Bn <- if (nm == "grav") BEN_NP else MP_NP
    if (is.null(Bn)) next
    Eb <- as.vector(Bn %*% pi_)
    res[paste0("np_excess_", nm)] <- res[["np_gap_obs"]] - gap(Eb, idx)
    for (g in c("E", "N")) res[sprintf("np_dep_%s_%s", nm, g)] <- mean_if(100 * (o_np - Eb)[idx], tE == g)
  }
  # out-degree, with land area held fixed, and with coverage as well
  od_ <- 100 * trk$out_degree[idx]
  X1 <- cbind(E = (tE == "E") * 1, M = (tE == "M") * 1, land = log(trk$land_km2[idx]))
  res["outdeg_land"] <- slope_fit(od_, X1)[2]
  res["outdeg_land_cov"] <- slope_fit(od_, cbind(X1, cov = log(trk$devices[idx] / pop[idx])))[2]
  res
}

# ---- full data ------------------------------------------------------------------------------------------------------------------
# published values, as printed (the number of decimals sets the precision of the comparison)
REF_S <- c(sg_a_psi_EN = "1.67", sg_b_psi_EN = "0.48", sg_c_psi_EN = "0.41", sg_d_psi_EN = "0.36", sg_e_psi_EN = "0.18",
           np_a_psi_EN = "1.86", np_b_psi_EN = "0.48", np_c_psi_EN = "0.40", np_d_psi_EN = "0.37", np_e_psi_EN = "0.20",
           sg_g_RACE = "-0.053", sg_g_DPI = "-0.029", sg_b_pc_psi_EN = "0.44", sg_b_pclf_psi_EN = "0.39",
           sg_c15_psi_EN = "0.31", sg_c_east_psi_XN = "0.72", sg_c_east_psi_EN_other = "0.32",
           gap_obs = "1.86", gap_grav = "1.41", gap_nojobs = "1.39", gap_dist = "1.38", gap_mp = "1.38",
           excess_grav = "0.45", excess_mp = "0.48", excess_pclf = "0.31", excess_mppclf = "0.36",
           dep_grav_E = "0.32", dep_grav_N = "-1.61", dep_nojobs_E = "1.48", dep_nojobs_N = "-0.41", dep_dist_E = "1.8",
           dep_dist_N = "-0.1", dep_mp_E = "0.78", dep_mp_N = "-1.19", dep_pclf_E = "0.1", dep_pclf_N = "-1.4",
           shortfall_grav = "-19.65", ratio_grav_E2N = "0.98", ratio_nojobs_E2N = "0.81", ratio_grav_N2N = "1.24",
           qdep_grav_E_Q4 = "1.24", qdep_grav_E_Q1 = "-0.11", qdep_grav_N_Q1 = "-2.52",
           excess_interior_pclf = "0.35", np_excess_grav = "0.42", np_excess_mp = "0.40", outdeg_land = "3.61",
           outdeg_land_cov = "1.89", far20_obs_N = "23.6", far20_grav_N = "26.6", far20_obs_E = "13.1", far20_grav_E = "12.1")
REF <- setNames(as.numeric(REF_S), names(REF_S))
DEC <- setNames(nchar(sub("^-?[0-9]*\\.?", "", REF_S)), names(REF_S))
t0 <- Sys.time()
STORE <- TRUE
full <- stats_for(seq_len(n), which(offd, arr.ind = TRUE))
STORE <- FALSE
say("Full data: %d statistics in %.0f seconds", length(full), as.numeric(difftime(Sys.time(), t0, units = "secs")))
FULL <- data.frame(statistic = names(full), estimate = unname(full), published = unname(REF[names(full)]))
write.csv(FULL, file.path(OUT, "tract_full.csv"), row.names = FALSE)
chk <- FULL[!is.na(FULL$published), ]
chk$rounded <- mapply(function(e, d) round(e, d), chk$estimate, DEC[chk$statistic])
chk$difference <- round(chk$estimate - chk$published, 3)
print(format(chk, digits = 4), row.names = FALSE)
# agreement: the estimate, rounded as the paper rounds it, is within one unit of the last printed digit
bad <- chk$statistic[abs(chk$rounded - chk$published) > 1.01 * 10^(-DEC[chk$statistic])]
if (length(bad)) say("Check these against the paper: %s", paste(bad, collapse = ", ")) else
  say("All %d published values reproduced to the precision printed in the paper.", nrow(chk))

# ---- spatial block bootstrap ----------------------------------------------------------------------------------------------
one_rep <- function(draw, members) {
  idx <- unlist(members[draw], use.names = FALSE)
  ab <- which(outer(idx, idx, "!="), arr.ind = TRUE)
  out <- tryCatch(stats_for(idx, ab), error = function(e) { message("replicate failed: ", conditionMessage(e)); NULL })
  if (is.null(out)) return(rep(NA_real_, length(full)))
  out[names(full)]
}
runs <- if (mode == "check") list(K40 = 2L) else list(K40 = B, K20 = max(1L, B %/% 2L), K80 = max(1L, B %/% 2L))
SUM <- list()
for (nm in names(runs)) {
  K <- as.integer(sub("K", "", nm))
  cl <- trk[[paste0("k", K)]]
  members <- lapply(0:(K - 1), function(c) which(cl == c))
  set.seed(CONFIG$seed + K)
  draws <- matrix(sample.int(K, K * runs[[nm]], replace = TRUE), ncol = K, byrow = TRUE)
  w <- if (mode == "check") 1L else WORKERS
  say("K = %d: %d replicates on %d workers, started %s", K, nrow(draws), w, format(Sys.time(), "%H:%M"))
  t0 <- Sys.time()
  reps <- parallel::mclapply(seq_len(nrow(draws)), function(r) one_rep(draws[r, ], members), mc.cores = w,
                             mc.preschedule = TRUE)
  R <- do.call(rbind, reps)
  colnames(R) <- names(full)
  # main statistics: all but the lake and ferry coefficients (not identified without the cluster of Vashon Island) and the
  # departures by income quartile (missing when no tract of a small cell is drawn)
  core <- grep("(LAKE|FERRY)$|^qdep_", names(full), value = TRUE, invert = TRUE)
  say("K = %d: done in %.1f minutes. Replicates that failed: %d. Replicates with all main statistics: %d of %d.",
      K, as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(is.na(R[, "gap_obs"])),
      sum(stats::complete.cases(R[, core, drop = FALSE])), nrow(R))
  if (mode == "check") {
    show <- c("gap_obs", "excess_grav", "excess_mp", "excess_pclf", "excess_mppclf", "sg_b_psi_EN", "sg_b_pclf_psi_EN",
              "sg_e_psi_EN", "np_b_psi_EN", "dep_grav_N")
    print(round(rbind(full = full[show], R[, show, drop = FALSE]), 3))
  }
  if (mode == "run") write.csv(R, file.path(OUT, sprintf("tract_boot_%s.csv", nm)), row.names = FALSE)
  SUM[[nm]] <- data.frame(K = K, statistic = names(full), estimate = unname(full), se = apply(R, 2, sd, na.rm = TRUE),
                          lo = apply(R, 2, quantile, 0.025, na.rm = TRUE), hi = apply(R, 2, quantile, 0.975, na.rm = TRUE),
                          replicates = colSums(!is.na(R)), row.names = NULL)
}
S <- do.call(rbind, SUM)
if (mode == "run") {
  write.csv(S, file.path(OUT, "tract_summary.csv"), row.names = FALSE)
  writeLines(c(sprintf("Run finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("%s; fixest %s", R.version.string, as.character(utils::packageVersion("fixest"))),
               sprintf("replicates: %s", paste(sprintf("%s %d", names(runs), unlist(runs)), collapse = "; ")),
               sprintf("seed %d + K; clusters from k-means with random_state 7 (S2 Table Q)", CONFIG$seed),
               "Replicates without the cluster of Vashon Island cannot identify the ferry indicator: the models of the flows",
               "leave it out, and the benchmarks, which predict over all destinations, use its full-data coefficient."),
             file.path(OUT, "tract_run_info.txt"))
  say("Wrote %s", file.path(OUT, "tract_summary.csv"))
} else {
  say("Check finished. If both test replicates have all main statistics, start the full run.")
}
