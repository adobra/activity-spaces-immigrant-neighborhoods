# review7_car.R  (review 7, F11)
# The adjusted and race-adjusted network regressions with a conditional autoregressive (CAR) prior for the sender and
# receiver effects of the tracts, in place of independent bivariate normal effects. The model is the tobit social
# relations model of the paper (Eqs 3 to 5), with the same covariates, censoring floor, and priors for the coefficients,
# the residual variance, and the dyadic correlation. The tract effects follow a separable Leroux CAR prior:
#   (a, b) ~ matrix normal with row precision Q(lambda) = (1 - lambda) I + lambda (D - W) and column covariance Sigma,
# where W links each tract with its six nearest tracts (made symmetric) and D holds the numbers of neighbors. With
# lambda = 0 this is the prior of the paper. Values of lambda near 1 make the effects of neighboring tracts alike.
# lambda has a uniform prior on 0, 0.01, ..., 0.99 and is drawn from its full conditional on this grid. The prior of
# Sigma^-1 is Wishart((4 I)^-1, 4), as in the paper.
# The sampler is written for this script, because amen has no spatial prior. It has Gibbs steps for the latent variables
# of the censored pairs, a joint draw of the coefficients and tract effects, the residual variance, Sigma, and lambda,
# and amen's Metropolis step for the dyadic correlation. It targets the posterior given the pairs of different tracts,
# which is the posterior of the paper's fits (they draw the latent variables of the tracts paired with themselves).
# A prototype of this sampler in Python, run with lambda fixed at 0 on the paper's data, reproduced the adjusted and
# race-adjusted models of the paper.
#
# Runs (each 11,000 iterations, every 10th saved, the first 100 saved samples dropped, as in the paper):
#   car_adj, car_race   adjusted and race-adjusted models with the CAR prior (lambda estimated)
#   iid_adj, iid_race   the same with lambda = 0, which must reproduce the models of the paper (a check of the sampler)
#
# Run from a terminal (about 10 to 40 minutes per fit; the four fits run in parallel):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_car.R check                # 300 iterations of car_adj and iid_adj, a few minutes
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript code/review7/review7_car.R fit all 4
#   Rscript code/review7/review7_car.R summary
# Needs: install.packages("coda")
# Outputs: ~/safegraph2_data/derived/review7/fits/<run>.rds (outside Dropbox);
#          Analysis/sensitivity/review7/car_summary.csv

CONFIG <- list(
  project = Sys.getenv("R7_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R7_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor = 1e-6, nscan = 10000, burn = 1000, odens = 10, drop = 100, seed = 2026)
RUNS <- list(car_adj = list(race = FALSE, lambda = NA), car_race = list(race = TRUE, lambda = NA),
             iid_adj = list(race = FALSE, lambda = 0), iid_race = list(race = TRUE, lambda = 0))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "summary"
if (mode == "test") mode <- "check"
if (!mode %in% c("check", "fit", "summary")) stop("The first argument must be check, fit, or summary.", call. = FALSE)
if (!requireNamespace("coda", quietly = TRUE)) stop("Install the coda package first: install.packages(\"coda\")", call. = FALSE)
P0 <- CONFIG$project; Q0 <- CONFIG$private
FITS <- file.path(Q0, "review7", "fits")
OUT <- file.path(P0, "Analysis", "sensitivity", "review7")
for (d in c(FITS, OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

# ---- data (as in code/ame_models_rev12.R) --------------------------------------------------------------------------------
raw <- read.csv(file.path(Q0, "ame", "theta_397.csv"), check.names = FALSE, colClasses = "character")
ids <- raw[[1]]; n <- length(ids)
theta <- matrix(as.numeric(as.matrix(raw[, -1])), n, n, dimnames = list(ids, colnames(raw)[-1]))
theta <- theta[ids, ids]
INP <- file.path(P0, "Analysis", "ame", "inputs")
nod <- read.csv(file.path(INP, "nodal_covariates.csv"), colClasses = c(tract10 = "character", group = "character"))
nod <- nod[match(ids, nod$tract10), ]
stopifnot(identical(nod$tract10, ids))
dy <- read.csv(file.path(INP, "dyadic_covariates.csv.gz"), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij <- cbind(match(dy$home_tract10, ids), match(dy$dest_tract10, ids))
stopifnot(!anyNA(ij), nrow(ij) == n * (n - 1))
DK <- matrix(0, n, n); DK[ij] <- dy$dist_km
CM <- matrix(0, n, n); CM[ij] <- dy$commuters
off <- row(DK) != col(DK)
zs <- function(x) (x - mean(x)) / sd(x)
zd <- function(M) { v <- M[off]; Z <- (M - mean(v)) / sd(v); diag(Z) <- 0; Z }
r3 <- read.csv(file.path(P0, "Data", "acs", "B03002_acs5_2019_tracts_53033.csv"), colClasses = c(GEOID = "character"))
r3 <- r3[match(ids, r3$GEOID), ]
stopifnot(identical(r3$GEOID, ids))
tot <- r3$B03002_001E
G5 <- cbind(r3$B03002_003E, r3$B03002_004E, r3$B03002_006E, r3$B03002_012E)
G5 <- cbind(G5, tot - rowSums(G5)) / tot
RACE <- matrix(0, n, n)
for (g in seq_len(ncol(G5))) RACE <- RACE + abs(outer(G5[, g], G5[, g], "-"))
RACE <- RACE / 2
lab <- unname(c(enclave = "E", mixed = "M", native = "N")[nod$group])
stopifnot(!anyNA(lab))
types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")
# neighbors: the six nearest centers of population (longitude scaled by the cosine of the latitude), made symmetric
trk <- read.csv(file.path(P0, "Analysis", "sensitivity", "review5", "inputs", "tracts_review5.csv"),
                colClasses = c(tract10 = "character"))
trk <- trk[match(ids, trk$tract10), ]
stopifnot(identical(trk$tract10, ids))
xy <- cbind(trk$lon * cos(47.5 * pi / 180), trk$lat)
dd <- as.matrix(dist(xy)); diag(dd) <- Inf
W <- matrix(0, n, n)
for (j in seq_len(n)) W[j, order(dd[j, ])[1:6]] <- 1
W <- pmax(W, t(W))
RL <- diag(rowSums(W)) - W
MU <- eigen(RL, symmetric = TRUE, only.values = TRUE)$values
LAM <- seq(0, 0.99, by = 0.01)
LOGDET <- vapply(LAM, function(l) sum(log(1 - l + l * MU)), 0)    # log |Q(lambda)|

design <- function(race) {
  Xl <- list(intercept = matrix(1, n, n))
  for (nm in c("land", "dens", "mhi", "transit")) {
    v <- switch(nm, land = zs(log(nod$land_km2)), dens = zs(log(nod$density)), mhi = zs(log(nod$mhi)),
                transit = zs(log1p(nod$transit_freq)))
    Xl[[nm]] <- matrix(v, n, n, byrow = TRUE)                    # x_jk = characteristic of the destination k
  }
  Xl$dist <- zd(log(pmax(DK, 0.1)))
  Xl$comm <- zd(log1p(CM))
  if (race) Xl$race <- zd(RACE)
  for (t in types) { M <- outer(lab == substr(t, 1, 1), lab == substr(t, 3, 3)) * 1; diag(M) <- 0; Xl[[t]] <- M }
  Xl
}

# ---- the sampler ---------------------------------------------------------------------------------------------------------
car_fit <- function(race, lambda, nscan, burn, odens, seed) {
  set.seed(seed)
  Xl <- design(race); K <- length(Xl); nms <- names(Xl)
  Y <- pmax(log(theta / CONFIG$floor), 0); Y[!off] <- NA
  cens <- off & Y == 0
  Xo <- vapply(Xl, function(M) M[off], numeric(sum(off)))          # ordered pairs x K
  yv <- Y[off]
  N <- length(yv)
  # prior of the coefficients: g-prior over the ordered pairs with a ridge, flatter for the intercept (S1 Appendix)
  g <- 4 * N * mean((yv - mean(yv))^2)
  XtX <- crossprod(Xo)
  Qb <- XtX / g + diag(diag(XtX)) / g^2
  V0 <- solve(Qb); V0[1, 1] <- V0[1, 1] + sqrt(g) - g / n^2
  Qb <- solve(V0)
  # unordered pairs j < k: u = z_jk + z_kj and w = z_jk - z_kj are independent given the parameters
  up <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  J <- up[, 1]; Kk <- up[, 2]; m <- length(J)
  JK <- cbind(J, Kk); KJ <- cbind(Kk, J)
  S <- vapply(Xl, function(M) M[JK] + M[KJ], numeric(m))
  Dd <- vapply(Xl, function(M) M[JK] - M[KJ], numeric(m))
  P <- K + 2 * n; ia <- K + seq_len(n); ib <- K + n + seq_len(n)
  gram <- function(A, plus) {                                       # cross-products of the design of u (plus) or w
    G <- matrix(0, P, P)
    if (plus) {
      cs <- rowsum(rbind(A, A), c(J, Kk)); Ga <- cs; Gb <- cs
      Aa <- (n - 2) * diag(n) + 1; Aab <- Aa
    } else {
      cs <- rowsum(rbind(A, -A), c(J, Kk)); Ga <- cs; Gb <- -cs
      Aa <- n * diag(n) - 1; Aab <- -Aa
    }
    G[1:K, 1:K] <- crossprod(A)
    G[1:K, ia] <- t(Ga); G[ia, 1:K] <- Ga
    G[1:K, ib] <- t(Gb); G[ib, 1:K] <- Gb
    G[ia, ia] <- Aa; G[ib, ib] <- Aa
    G[ia, ib] <- Aab; G[ib, ia] <- t(Aab)
    G
  }
  Gu <- gram(S, TRUE); Gw <- gram(Dd, FALSE)
  # censored entries above and below the diagonal, with the positions of their transposes
  lin <- function(rc) rc[, 1] + (rc[, 2] - 1) * n
  cu_rc <- which(cens & upper.tri(cens), arr.ind = TRUE); cl_rc <- which(cens & lower.tri(cens), arr.ind = TRUE)
  TRI <- list(list(i = lin(cu_rc), t = lin(cu_rc[, 2:1, drop = FALSE])),
              list(i = lin(cl_rc), t = lin(cl_rc[, 2:1, drop = FALSE])))
  Xb <- function(beta) { M <- matrix(0, n, n); for (k in seq_len(K)) M <- M + beta[k] * Xl[[k]]; M }
  # starting values
  beta <- c(mean(yv), rep(0, K - 1)); a <- rep(0, n); b <- rep(0, n)
  s2 <- var(yv); rho <- 0.1; Sab <- diag(2); lam <- if (is.na(lambda)) 0.5 else lambda
  Z <- Y; Z[!off] <- 0; Z[cens] <- -1
  nsave <- nscan %/% odens
  keep <- matrix(NA_real_, nsave, K + 12, dimnames = list(NULL, c(nms, "va", "cab", "vb", "ve", "rho", "lambda",
                                                                    "aE", "aM", "aN", "bE", "bM", "bN")))
  asum <- numeric(n); bsum <- numeric(n)
  s <- 0
  t0 <- Sys.time()
  for (it in seq_len(burn + nscan)) {
    # latent variables of the censored pairs, given those of the reverse pairs
    EZ <- Xb(beta) + outer(a, b, "+")
    sz <- sqrt(s2 * (1 - rho^2))
    for (tr in TRI) {
      ez <- EZ[tr$i] + rho * (Z[tr$t] - EZ[tr$t])
      lp <- log(runif(length(ez))) + pnorm((0 - ez) / sz, log.p = TRUE)
      Z[tr$i] <- ez + sz * qnorm(lp, log.p = TRUE)
    }
    # joint draw of the coefficients and the tract effects
    u <- Z[JK] + Z[KJ]; w <- Z[JK] - Z[KJ]
    Zo <- Z; diag(Zo) <- 0
    Rr <- rowSums(Zo); Cc <- colSums(Zo)
    cu <- 1 / (2 * (1 + rho)); cw <- 1 / (2 * (1 - rho))
    h <- c(as.vector(crossprod(S, u)) * cu + as.vector(crossprod(Dd, w)) * cw,
           (Rr + Cc) * cu + (Rr - Cc) * cw, (Rr + Cc) * cu + (Cc - Rr) * cw) / s2
    QL <- (1 - lam) * diag(n) + lam * RL
    Om <- solve(Sab)
    Qp <- matrix(0, P, P); Qp[1:K, 1:K] <- Qb
    Qp[ia, ia] <- Om[1, 1] * QL; Qp[ib, ib] <- Om[2, 2] * QL; Qp[ia, ib] <- Om[1, 2] * QL; Qp[ib, ia] <- Om[2, 1] * QL
    R <- chol((Gu * cu + Gw * cw) / s2 + Qp)
    th <- backsolve(R, forwardsolve(t(R), h)) + backsolve(R, rnorm(P))
    beta <- th[1:K]; a <- th[ia]; b <- th[ib]
    # residual variance, prior as in amen
    E <- Z - (Xb(beta) + outer(a, b, "+"))
    e1 <- E[JK]; e2 <- E[KJ]
    s2 <- 1 / rgamma(1, shape = (1 + 2 * m) / 2, rate = (1 + sum((e1 + e2)^2 * cu + (e1 - e2)^2 * cw)) / 2)
    # dyadic correlation: amen's random-walk Metropolis step with the arc-sine prior
    s11 <- sum(e1^2 + e2^2) / s2; s12 <- sum(e1 * e2) / s2
    sr <- 2 * (1 - cor(e1, e2)^2) / sqrt(m)
    llr <- function(r) -0.5 * (m * log(1 - r^2) + (s11 - 2 * r * s12) / (1 - r^2)) - 0.5 * log(1 - r^2)
    r1 <- rho + sr * rnorm(1)
    if (abs(r1) < 1 && log(runif(1)) < llr(r1) - llr(rho)) rho <- r1
    # covariance of the tract effects
    Th <- cbind(a, b)
    Sab <- solve(stats::rWishart(1, 4 + n, solve(4 * diag(2) + crossprod(Th, QL %*% Th)))[, , 1])
    # spatial parameter, from its full conditional on the grid
    if (is.na(lambda)) {
      Om <- solve(Sab)
      TT <- crossprod(Th); TR <- crossprod(Th, RL %*% Th)
      lp <- LOGDET - 0.5 * vapply(LAM, function(l) sum(Om * ((1 - l) * TT + l * TR)), 0)
      lam <- sample(LAM, 1, prob = exp(lp - max(lp)))
    }
    if (it > burn && (it - burn) %% odens == 0) {
      s <- s + 1
      keep[s, ] <- c(beta, Sab[1, 1], Sab[1, 2], Sab[2, 2], s2, rho, lam,
                     tapply(a, lab, mean)[c("E", "M", "N")], tapply(b, lab, mean)[c("E", "M", "N")])
      asum <- asum + a; bsum <- bsum + b
    }
    if (it %% 1000 == 0) say("  iteration %d of %d, %.1f minutes", it, burn + nscan,
                             as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
  list(draws = keep, a_mean = setNames(asum / s, ids), b_mean = setNames(bsum / s, ids),
       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
       settings = list(race = race, lambda = lambda, nscan = nscan, burn = burn, odens = odens, seed = seed, K = K,
                       names = nms, neighbors = "six nearest, symmetric", lambda_grid = range(LAM)))
}

# identified quantities from the saved draws: log odds ratios, contrasts (Eq 6 of the paper), cyclic asymmetry
quantities <- function(D) {
  am <- D[, c("aE", "aM", "aN")]; colnames(am) <- c("E", "M", "N")
  bm <- D[, c("bE", "bM", "bN")]; colnames(bm) <- c("E", "M", "N")
  dl <- list()
  for (t in c(types, "N2N")) {
    u <- substr(t, 1, 1); v <- substr(t, 3, 3)
    dl[[t]] <- (if (t == "N2N") 0 else D[, t]) + am[, u] + bm[, v] - am[, "N"] - bm[, "N"]
  }
  out <- cbind(psi_EN = D[, "E2E"] - D[, "E2N"] - D[, "N2E"], psi_MN = D[, "M2M"] - D[, "M2N"] - D[, "N2M"],
               psi_EM = D[, "E2E"] + D[, "M2M"] - D[, "E2M"] - D[, "M2E"],
               delta_E2N = dl$E2N, delta_N2E = dl$N2E, n2e_minus_e2n = dl$N2E - dl$E2N,
               cyclic = ((dl$E2M - dl$M2E) + (dl$M2N - dl$N2M) + (dl$N2E - dl$E2N)) / 6)
  cbind(D[, setdiff(colnames(D), c("aE", "aM", "aN", "bE", "bM", "bN")), drop = FALSE], out)
}

fit_file <- function(run) file.path(FITS, paste0(run, ".rds"))
if (mode %in% c("fit", "check")) {
  sel <- if (mode == "check") c("car_adj", "iid_adj") else args[-1]
  workers <- 1L
  if (length(sel) && grepl("^[0-9]+$", sel[length(sel)])) { workers <- as.integer(sel[length(sel)]); sel <- sel[-length(sel)] }
  if (!length(sel) || identical(sel, "all")) sel <- names(RUNS)
  bad <- setdiff(sel, names(RUNS))
  if (length(bad)) stop("Unknown runs: ", paste(bad, collapse = ", "), call. = FALSE)
  if (mode == "check") workers <- 2L
  todo <- if (mode == "check") sel else sel[!file.exists(vapply(sel, fit_file, ""))]
  say("%d fits to run on %d workers, started %s", length(todo), workers, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(todo, function(run) {
    r <- RUNS[[run]]
    seed <- CONFIG$seed + match(run, names(RUNS))
    if (mode == "check") {
      f <- car_fit(r$race, r$lambda, nscan = 200, burn = 100, odens = 1, seed = seed)
      q <- quantities(f$draws)
      return(sprintf("%s (check): %.1f minutes; posterior means: psi_EN %.3f, rho %.3f, s2 %.2f, va %.2f, vb %.2f, lambda %.2f",
                     run, f$minutes, mean(q[, "psi_EN"]), mean(q[, "rho"]), mean(q[, "ve"]), mean(q[, "va"]),
                     mean(q[, "vb"]), mean(q[, "lambda"])))
    }
    f <- car_fit(r$race, r$lambda, CONFIG$nscan, CONFIG$burn, CONFIG$odens, seed)
    saveRDS(f, fit_file(run))
    sprintf("%s: done in %.1f minutes", run, f$minutes)
  }, mc.cores = workers, mc.preschedule = FALSE)
  say("%s", paste(unlist(res), collapse = "\n"))
  if (mode == "check") say("The iid_adj check should be near the adjusted model of the paper: psi_EN 0.53, rho 0.13, s2 7.88, va 1.18, vb 2.10.")
  quit(save = "no")
}

# ---- summary ------------------------------------------------------------------------------------------------------------
diag_col <- function(x, f) if (sd(x) == 0) NA_real_ else tryCatch(f(x), error = function(e) NA_real_)
rows <- list()
for (run in names(RUNS)) {
  if (!file.exists(fit_file(run))) next
  f <- readRDS(fit_file(run))
  q <- quantities(f$draws)[-seq_len(CONFIG$drop), , drop = FALSE]
  pos <- colSums(q > 0); neg <- colSums(q <= 0)
  rows[[run]] <- data.frame(
    run = run, parameter = colnames(q), mean = colMeans(q), sd = apply(q, 2, sd),
    lo = apply(q, 2, quantile, 0.025), hi = apply(q, 2, quantile, 0.975),
    post_odds_positive = ifelse(neg == 0, Inf, pos / neg),
    ess = apply(q, 2, diag_col, function(x) as.numeric(coda::effectiveSize(coda::mcmc(x)))),
    geweke_z = apply(q, 2, diag_col, function(x) as.numeric(coda::geweke.diag(coda::mcmc(x))$z)),
    minutes = f$minutes, row.names = NULL)
}
if (!length(rows)) stop("No fits found in ", FITS, call. = FALSE)
S <- do.call(rbind, rows)
key <- c("psi_EN", "psi_MN", "psi_EM", "delta_E2N", "delta_N2E", "n2e_minus_e2n", "cyclic", "race", "dist", "lambda",
         "rho", "ve", "va", "vb")
print(S[S$parameter %in% key, c("run", "parameter", "mean", "sd", "lo", "hi", "post_odds_positive", "ess", "geweke_z")],
      digits = 3, row.names = FALSE)
say(paste("Paper (S1 Table I, independent effects): adjusted psi_EN 0.53 [0.42, 0.67], posterior SD 0.063, jackknife SE",
          "0.227; race-adjusted psi_EN 0.04 [-0.12, 0.19], SD 0.081, jackknife SE 0.394; dissimilarity -0.15 [-0.18, -0.13],",
          "SD 0.013, jackknife SE 0.094. The Bayes factors of the paper are the posterior odds of a positive value",
          "(or their inverse for a negative hypothesis), because the prior odds are 1."))
write.csv(S, file.path(OUT, "car_summary.csv"), row.names = FALSE)
say("Wrote %s", file.path(OUT, "car_summary.csv"))
