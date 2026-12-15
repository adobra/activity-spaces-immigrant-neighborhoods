# review7_common.R
# Shared inputs and functions for the R scripts of review 7 (code/review7/review7_*.R). Each script sources this file.
# The gravity models, benchmarks, and spatial block bootstrap follow code/review5/review5_tract.R, which produced S2
# Tables G and H of revision 40.
#
# Paths can be changed with environment variables:
#   R7_PROJECT  the project folder               (default: PROJECT_DIR, else the working directory)
#   R7_PRIVATE  SafeGraph-derived data, outside Dropbox   (default: SAFEGRAPH_DIR/derived, else ~/safegraph2_data/derived)

R7 <- list(
  project = Sys.getenv("R7_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R7_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived"))
)
R7$inputs  <- file.path(R7$project, "Analysis", "sensitivity", "review5", "inputs")   # public tract and pair covariates
R7$out     <- file.path(R7$project, "Analysis", "sensitivity", "review7")             # aggregate outputs of review 7
R7$priv7   <- file.path(R7$private, "review7")                                         # private inputs and fits
R7$theta   <- file.path(R7$private, "ame", "theta_397.csv")
dir.create(R7$out, recursive = TRUE, showWarnings = FALSE)
dir.create(R7$priv7, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))
need <- function(pkgs) {
  for (p in pkgs) if (!requireNamespace(p, quietly = TRUE))
    stop("Install the ", p, " package first: install.packages(\"", p, "\")", call. = FALSE)
}

# ---- tracts, relational strengths, pairs ---------------------------------------------------------------------------------
read_theta <- function(path, ids = NULL) {
  raw <- read.csv(path, check.names = FALSE, colClasses = "character")
  M <- matrix(as.numeric(as.matrix(raw[, -1])), nrow(raw), dimnames = list(raw[[1]], colnames(raw)[-1]))
  if (!is.null(ids)) M <- M[ids, ids]
  M
}
trk <- read.csv(file.path(R7$inputs, "tracts_review5.csv"),
                colClasses = c(tract10 = "character", type = "character", income_q = "character"))
ids <- trk$tract10
n <- length(ids)
typ <- trk$type
pi_ <- trk$pi; pop <- trk$pop; fbn <- trk$fb; nbn <- pop - fbn
offd <- matrix(TRUE, n, n); diag(offd) <- FALSE
dyr <- read.csv(file.path(R7$inputs, "dyads_review5.csv.gz"),
                colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
kk <- cbind(match(dyr$home_tract10, ids), match(dyr$dest_tract10, ids))
stopifnot(!anyNA(kk), nrow(kk) == n * (n - 1))
pm <- function(v) { M <- matrix(0, n, n); M[kk] <- v; M }
DIST <- pm(dyr$dist_km); DISTPC <- pm(dyr$dist_pc_km)
zs <- function(x) (x - mean(x)) / sd(x)
zd <- function(M) { v <- M[offd]; Z <- (M - mean(v)) / sd(v); Z[!offd] <- 0; Z }
rowshares <- function(M) M / rowSums(M)
away_shares <- function(M) { M[!offd] <- 0; M / rowSums(M) }

# matrices of covariates on the n x n grid; MATS is filled by the scripts with the outcomes they use
MATS <- list()
add_spline <- function(D, mask, prefix) {
  b <- splines::ns(log(D[mask]), df = 4)
  for (j in 1:4) { M <- matrix(0, n, n); M[mask] <- b[, j]; MATS[[paste0(prefix, j)]] <<- M }
  paste0(prefix, 1:4)
}
add_types <- function(t, prefix = "") {
  out <- character(0)
  for (k in c("E2E", "E2M", "M2E", "M2M")) {
    M <- outer(t == substr(k, 1, 1), t == substr(k, 3, 3)) * 1; M[!offd] <- 0
    MATS[[paste0(prefix, k)]] <<- M
    out <- c(out, paste0(prefix, k))
  }
  out
}
INTER <- add_types(typ)
NSg <- add_spline(DIST, offd, "NS")
NSpc <- add_spline(DISTPC, offd, "NSPC")
MATS$LAKE <- pm(dyr$lake); MATS$FERRY <- pm(dyr$ferry)
MATS$COMM <- zd(log1p(pm(dyr$commuters)))
MATS$DINC <- zd(pm(dyr$dinc)); MATS$DDENS <- zd(pm(dyr$ddens))
MATS$RACE <- zd(pm(dyr$race_diss)); MATS$DPI <- zd(pm(dyr$dpi))
MATS$LPOP <- matrix(log(pop), n, n, byrow = TRUE)
MATS$LJOBS <- matrix(log1p(trk$jobs), n, n, byrow = TRUE)

# ---- model fitting (as in review5_tract.R) -------------------------------------------------------------------------------
pairs_df <- function(ab, idx, cols) {
  df <- data.frame(fo = ab[, 1], fd = ab[, 2])
  k2 <- cbind(idx[ab[, 1]], idx[ab[, 2]])
  for (nm in cols) df[[nm]] <- MATS[[nm]][k2]
  df
}
# PPML with fixed effects. A covariate that does not vary among the pairs of a replicate is left out, and its coefficient
# is returned as NA, as is the coefficient of any covariate that fixest drops as collinear.
ppml <- function(df, y, x, fe) {
  keep <- x[vapply(x, function(v) { u <- df[[v]]; any(u != u[1]) }, logical(1))]
  if (!length(keep)) stop("no covariate varies")
  f <- as.formula(paste(y, "~", paste(keep, collapse = " + "), "|", fe))
  m <- fixest::fepois(f, data = df, glm.iter = 100, notes = FALSE)
  b <- setNames(rep(NA_real_, length(x)), x)
  cb <- coef(m)
  cb <- cb[names(cb) %in% x]
  b[names(cb)] <- cb
  b
}
safe_ppml <- function(...) tryCatch(ppml(...), error = function(e) NULL)
psis <- function(b, pre, tp = "") {
  g <- function(k) b[[paste0(tp, k)]]
  r <- c(g("E2E"), g("M2M"), g("E2E") + g("M2M") - g("E2M") - g("M2E"))
  setNames(r, paste0(pre, c("psi_EN", "psi_MN", "psi_EM")))
}
# Dyad-robust variance of a PPML model with origin and destination fixed effects (Aronow, Samii, and Assenova 2015), as
# in code/ppml_gravity.py: the scores of all pairs that share a tract may be correlated.
ppml_dyad <- function(df, y, x) {
  f <- as.formula(paste(y, "~", paste(x, collapse = " + "), "| fo + fd"))
  m <- fixest::fepois(f, data = df, glm.iter = 100, notes = FALSE)
  ob <- fixest::obs(m)
  b <- coef(m)[x]
  if (anyNA(b)) stop("a covariate was dropped")
  X <- as.matrix(df[ob, x, drop = FALSE])
  mu <- as.vector(fitted(m))
  yy <- df[[y]][ob]
  Xt <- fixest::demean(X, f = df[ob, c("fo", "fd")], weights = mu, tol = 1e-10, iter = 20000, notes = FALSE)
  Xt <- as.matrix(Xt)
  S <- Xt * (yy - mu)
  bread <- solve(crossprod(Xt, Xt * mu))
  node <- rowsum(rbind(S, S), c(df$fo[ob], df$fd[ob]))
  meat <- crossprod(node)
  key <- paste(pmin(df$fo[ob], df$fd[ob]), pmax(df$fo[ob], df$fd[ob]))
  D <- rowsum(S, key)
  meat <- meat - crossprod(D)
  V <- bread %*% meat %*% bread
  dimnames(V) <- list(x, x)
  list(b = b, V = V)
}
lin <- function(fit, w) {               # estimate and dyad-robust 95% interval of a linear combination
  w <- w[names(fit$b)]; w[is.na(w)] <- 0
  e <- sum(w * fit$b); se <- sqrt(as.numeric(t(w) %*% fit$V %*% w))
  c(estimate = e, se = se, lo = e - 1.96 * se, hi = e + 1.96 * se)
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
# Fits used for predictions over all destinations. A coefficient that a replicate cannot identify (in practice only the
# ferry indicator) takes its full-data value, stored in FULLB by the full-data run.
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
# margin-preserving benchmark: the distance decay of a gravity model of the flows, scaled to the observed margins
margin_preserving <- function(df, y, spl, extra, R, C, key) {
  b <- fit_for_prediction(df, y, c(INTER, spl, extra), "fo + fd", key)
  if (is.null(b)) return(NULL)
  Eta <- matrix(0, n, n)
  for (nm in c(spl, extra)) Eta <- Eta + b[[nm]] * MATS[[nm]]
  W0 <- exp(Eta - max(Eta[offd])); W0[!offd] <- 0
  W <- ipf(W0, R, C)
  W / rowSums(W)
}
gap <- function(E, idx, f = fbn, nb = nbn) {
  ff <- f[idx]; nn <- nb[idx]; e <- E[idx]
  100 * (sum(ff * e) / sum(ff) - sum(nn * e) / sum(nn))
}
mean_if <- function(v, m) if (any(m)) mean(v[m]) else NA_real_

# ---- spatial block bootstrap (as in review5_tract.R) ------------------------------------------------------------------
# stats_fun(idx, ab) returns a named vector of statistics for the drawn tracts idx (with repeats for copies) and the
# ordered pairs ab of distinct copies. Returns the summary (estimate, se, 95% percentile interval) for each K.
spatial_bootstrap <- function(stats_fun, full, runs, workers, seed = 7, tag = "boot", save_reps = TRUE) {
  SUM <- list()
  for (nm in names(runs)) {
    K <- as.integer(sub("K", "", nm))
    cl <- trk[[paste0("k", K)]]
    members <- lapply(0:(K - 1), function(c) which(cl == c))
    set.seed(seed + K)
    draws <- matrix(sample.int(K, K * runs[[nm]], replace = TRUE), ncol = K, byrow = TRUE)
    say("%s, K = %d: %d replicates on %d workers, started %s", tag, K, nrow(draws), workers, format(Sys.time(), "%H:%M"))
    t0 <- Sys.time()
    one <- function(r) {
      idx <- unlist(members[draws[r, ]], use.names = FALSE)
      ab <- which(outer(idx, idx, "!="), arr.ind = TRUE)
      out <- tryCatch(stats_fun(idx, ab), error = function(e) { message("replicate failed: ", conditionMessage(e)); NULL })
      if (is.null(out)) return(rep(NA_real_, length(full)))
      out[names(full)]
    }
    reps <- parallel::mclapply(seq_len(nrow(draws)), one, mc.cores = workers, mc.preschedule = TRUE)
    Rm <- do.call(rbind, reps)
    colnames(Rm) <- names(full)
    say("%s, K = %d: done in %.1f minutes; %d of %d replicates complete", tag, K,
        as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(stats::complete.cases(Rm)), nrow(Rm))
    if (save_reps) write.csv(Rm, file.path(R7$out, sprintf("%s_reps_%s.csv", tag, nm)), row.names = FALSE)
    SUM[[nm]] <- data.frame(K = K, statistic = names(full), estimate = unname(full), se = apply(Rm, 2, sd, na.rm = TRUE),
                            lo = apply(Rm, 2, quantile, 0.025, na.rm = TRUE), hi = apply(Rm, 2, quantile, 0.975, na.rm = TRUE),
                            replicates = colSums(!is.na(Rm)), row.names = NULL)
  }
  do.call(rbind, SUM)
}
run_args <- function(default_B = 1000L, default_workers = 20L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else "check"
  B <- if (length(args) >= 2) as.integer(args[2]) else default_B
  W <- if (length(args) >= 3) as.integer(args[3]) else default_workers
  list(mode = mode, B = B, workers = W, args = args)
}
boot_runs <- function(mode, B) if (mode == "check") list(K40 = 2L) else list(K40 = B, K20 = max(1L, B %/% 2L), K80 = max(1L, B %/% 2L))
all_pairs <- which(offd, arr.ind = TRUE)
