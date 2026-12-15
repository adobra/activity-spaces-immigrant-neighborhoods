# review5_diag_refit.R
# Tests the explanation of the rerun (review5_typ_rerun.R): the adjusted model of the paper and the same model with the
# types of tracts as row and column covariates (typ_6) reach different posteriors because of the diagonal of the latent
# matrix Z. A tract paired with itself has no outcome, so the diagonal of Y is missing. amen redraws the diagonal of Z at
# every iteration for its normal and rank-likelihood families, but its tobit update (rZ_tob_fc) never changes it. The
# diagonal keeps its starting value for the whole run (the mean outcome plus the row and column means of the tract,
# about 11, while pairs of two different tracts average 3.7) and acts as 397 fixed observations. The two
# parametrizations treat these fixed values differently: the indicators of the types of pairs are zero on the diagonal,
# while the row and column type indicators are one.
# This script makes the tobit sampler treat the diagonal as missing data: after each tobit update, diag(Z) is drawn from
# its model distribution, normal with mean diag(EZ) and variance s2 (1 + rho), the draw amen makes for its normal family.
# Six fits with the settings of the paper (11,000 iterations, 1,000 burn-in, one sample saved every 10 iterations):
#   full_d1, full_d2   adjusted model of the paper, two seeds
#   typ_d1, typ_d2     the same model with the types of tracts as row and column covariates plus four interactions
#   race_d1            race-adjusted model of the paper
#   types_d1           model with the types of pairs only
# If the explanation is right, full_d* and typ_d* agree (R-hat near 1 over the four chains), and the log odds ratios move
# toward those of the fixed-effects tobit model, which uses only pairs of two different tracts. The summary compares each
# fit with the corresponding fit of the paper (or typ_6), which used amen's tobit update unchanged.
#
# Run from a terminal, in the repository folder:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review5/review5_diag_refit.R check   # about a minute: three iterations with and without the change
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript code/review5/review5_diag_refit.R fit 6
#   Rscript code/review5/review5_diag_refit.R summary
# The fit step takes about 40 minutes with 6 workers; fits that exist are skipped, so it can be repeated after an
# interruption. Needs amen and coda.
# Inputs: as review5_typ_rerun.R. Fits of the paper used for comparison (if present):
#   ~/safegraph2_data/derived/ame/fits/model6_tob.rds, model5_tob.rds; .../ame/rev12/m10.rds;
#   ~/safegraph2_data/derived/review5/fits/typ_6.rds
# Outputs: fits in ~/safegraph2_data/derived/review5/fits_diag/ (outside Dropbox), and in
#   Analysis/sensitivity/review5/: diag_refit_summary.csv, diag_refit_rhat.csv, diag_refit_info.txt

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R5_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor   = 1e-6,
  nscan   = 10000,             # the settings of the fits of the paper
  burn    = 1000,
  odens   = 10,                # 1,000 saved samples
  visit_seconds = 45,          # one typical interval between pings (S2 Fig A)
  median_hours  = 9.1          # median hours of assigned time per device
)

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "check"
if (!mode %in% c("check", "fit", "summary")) stop("Use: check, fit WORKERS, or summary", call. = FALSE)
for (p in c("amen", "coda", "parallel", "splines")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the ", p, " package first: install.packages(\"", p, "\")", call. = FALSE)
}
P <- CONFIG$project
Q <- CONFIG$private
OUT <- file.path(P, "Analysis", "sensitivity", "review5")
FITS <- file.path(Q, "review5", "fits_diag")
for (d in c(OUT, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(FITS))) stop("The fits must stay outside Dropbox.", call. = FALSE)
say <- function(...) message(sprintf(...))

# ---- the local copy of amen::ame used for the paper, and the same copy with the diagonal redrawn -------------------------
# As in the paper: a condition in the tobit starting values that current versions of R reject ('&&' on a vector) is
# corrected, and the sender and receiver effects of every saved draw are kept. Both copies also keep the diagonal of Z of
# every saved draw (ZDIAG), to show whether it changes.
src <- deparse(amen::ame, width.cutoff = 500L)
src <- gsub("!is\\.na\\(Z\\)\\s*&&\\s*Z\\s*<\\s*0", "!is.na(Z) & Z < 0", src)
patch_line <- function(src, pattern, before = "", after = "") {
  i <- grep(pattern, src)
  if (length(i) != 1) stop("Could not patch amen::ame: '", pattern, "' found ", length(i), " times.", call. = FALSE)
  src[i] <- paste0(before, src[i], after)
  src
}
src <- patch_line(src, "^\\s*APS\\s*<-\\s*BPS\\s*<-", after = "; ADRAWS <- NULL; BDRAWS <- NULL; ZDIAG <- NULL")
src <- patch_line(src, "^\\s*APS\\s*<-\\s*APS\\s*\\+\\s*a\\s*$",
                  after = "; ADRAWS <- rbind(ADRAWS, a); BDRAWS <- rbind(BDRAWS, b); ZDIAG <- rbind(ZDIAG, diag(Z))")
src <- patch_line(src, "^\\s*class\\(fit\\)\\s*<-", before = "fit$ADRAWS <- ADRAWS; fit$BDRAWS <- BDRAWS; fit$ZDIAG <- ZDIAG; ")
AME_ORIG <- eval(parse(text = src), envir = asNamespace("amen"))
# the change: after the tobit update of Z, draw the diagonal from its model distribution
src_diag <- patch_line(src, "^\\s*Z\\s*<-\\s*rZ_tob_fc\\(",
                       after = "; diag(Z) <- rnorm(nrow(Z), diag(EZ), sqrt(s2 * (1 + rho)))")
AME_DIAG <- eval(parse(text = src_diag), envir = asNamespace("amen"))

# ---- data ---------------------------------------------------------------------------------------------------------------
read_theta <- function(path) {
  raw <- read.csv(path, check.names = FALSE, colClasses = "character")
  ids <- raw[[1]]
  stopifnot(identical(colnames(raw)[-1], ids))
  matrix(as.numeric(as.matrix(raw[, -1])), length(ids), length(ids), dimnames = list(ids, ids))
}
theta_main <- read_theta(file.path(Q, "ame", "theta_397.csv"))
ids <- rownames(theta_main)
n <- length(ids)
INP <- file.path(P, "Analysis", "ame", "inputs")
nod <- read.csv(file.path(INP, "nodal_covariates.csv"), colClasses = c(tract10 = "character", group = "character"))
nod <- nod[match(ids, nod$tract10), ]
stopifnot(identical(nod$tract10, ids))
dy <- read.csv(file.path(INP, "dyadic_covariates.csv.gz"), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij <- cbind(match(dy$home_tract10, ids), match(dy$dest_tract10, ids))
stopifnot(!anyNA(ij), nrow(ij) == n * (n - 1))
D <- matrix(0, n, n); D[ij] <- dy$dist_km
CM <- matrix(0, n, n); CM[ij] <- dy$commuters
R5 <- file.path(OUT, "inputs")
trk <- read.csv(file.path(R5, "tracts_review5.csv"), colClasses = c(tract10 = "character"))
trk <- trk[match(ids, trk$tract10), ]
stopifnot(identical(trk$tract10, ids))
dy5 <- read.csv(file.path(R5, "dyads_review5.csv.gz"), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij5 <- cbind(match(dy5$home_tract10, ids), match(dy5$dest_tract10, ids))
DINC <- matrix(0, n, n); DINC[ij5] <- dy5$dinc
DDEN <- matrix(0, n, n); DDEN[ij5] <- dy5$ddens
off <- row(D) != col(D)
zs <- function(x) (x - mean(x)) / sd(x)
zd <- function(M) { v <- M[off]; Z <- (M - mean(v)) / sd(v); diag(Z) <- 0; Z }

r3 <- read.csv(file.path(P, "Data", "acs", "B03002_acs5_2019_tracts_53033.csv"), colClasses = c(GEOID = "character"))
r3 <- r3[match(ids, r3$GEOID), ]
stopifnot(identical(r3$GEOID, ids))
tot <- r3$B03002_001E
G5 <- cbind(r3$B03002_003E, r3$B03002_004E, r3$B03002_006E, r3$B03002_012E)
G5 <- cbind(G5, tot - rowSums(G5)) / tot
RACE <- matrix(0, n, n)
for (g in seq_len(ncol(G5))) RACE <- RACE + abs(outer(G5[, g], G5[, g], "-"))
RACE <- RACE / 2

lab <- c(enclave = "E", mixed = "M", native = "N")[nod$group]
XC <- cbind(land = zs(log(nod$land_km2)), dens = zs(log(nod$density)), mhi = zs(log(nod$mhi)),
            transit = zs(log1p(nod$transit_freq)), typeE = as.numeric(lab == "E"), typeM = as.numeric(lab == "M"))
rownames(XC) <- ids
floor_origin <- CONFIG$visit_seconds / (CONFIG$median_hours * 3600) / trk$devices
XR <- cbind(lfloor = zs(log(floor_origin)), typeE = as.numeric(lab == "E"), typeM = as.numeric(lab == "M"))
rownames(XR) <- ids

types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")
pairlab <- outer(lab, lab, function(a, b) paste0(a, "2", b))
ld <- log(pmax(D, 0.1))
NS <- splines::ns(ld[off], df = 4)
dn <- c("dist", "comm", "race", "dinc", "ddens", paste0("ns", 1:4), types)
XD <- array(0, c(n, n, length(dn)), dimnames = list(ids, ids, dn))
XD[, , "dist"] <- zd(ld)
XD[, , "comm"] <- zd(log1p(CM))
XD[, , "race"] <- zd(RACE)
XD[, , "dinc"] <- zd(DINC)
XD[, , "ddens"] <- zd(DDEN)
for (k in 1:4) { M <- matrix(0, n, n); M[off] <- NS[, k]; XD[, , paste0("ns", k)] <- zd(M) }
for (t in types) { M <- (pairlab == t) * 1; diag(M) <- 0; XD[, , t] <- M }
SPECS <- list(
  full               = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", types)),
  full_race          = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", "race", types)),
  full_spline        = list(col = c("land", "dens", "mhi", "transit"), dyad = c(paste0("ns", 1:4), "comm", types)),
  full_race_spline   = list(col = c("land", "dens", "mhi", "transit"), dyad = c(paste0("ns", 1:4), "comm", "race", types)),
  full_diff          = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", "dinc", "ddens", types)),
  full_race_diff     = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", "race", "dinc", "ddens", types)),
  full_typerc        = list(col = c("land", "dens", "mhi", "transit", "typeE", "typeM"), row = c("typeE", "typeM"),
                            dyad = c("dist", "comm", "E2E", "E2M", "M2E", "M2M"))
)
clusters <- trk$k40

outcome <- function(theta, floor) {
  if (identical(floor, "origin")) {
    Y <- pmax(log(theta / matrix(floor_origin, n, n)), 0)
  } else {
    Y <- pmax(log(theta / floor), 0)
  }
  Y <- matrix(Y, n, n, dimnames = list(ids, ids))
  diag(Y) <- NA
  Y
}


# ---- draws of the identified quantities (as in review5_network.R) ------------------------------------------------------
draws_of <- function(fit, labs) {
  B <- fit$BETA
  nm0 <- colnames(B)
  nm <- sub("\\.(row|col|dyad|node)$", "", nm0)
  dup <- nm %in% nm[duplicated(nm)]
  nm[dup] <- nm0[dup]                    # a covariate that enters both as row and as column keeps its suffix
  colnames(B) <- nm
  out <- cbind(B, fit$VC)
  bt <- function(t) if (t %in% colnames(B)) B[, t] else rep(0, nrow(B))
  out <- cbind(out,
               psi_EN = bt("E2E") - bt("E2N") - bt("N2E"),
               psi_MN = bt("M2M") - bt("M2N") - bt("N2M"),
               psi_EM = bt("E2E") + bt("M2M") - bt("E2M") - bt("M2E"))
  if (!is.null(fit$ADRAWS) && !is.null(fit$BDRAWS)) {
    am <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$ADRAWS[, labs == g, drop = FALSE]))
    bm <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$BDRAWS[, labs == g, drop = FALSE]))
    # with type indicators as row and column covariates, the type means enter through those coefficients
    amx <- am; bmx <- bm
    if ("typeE.row" %in% colnames(fit$BETA)) {
      bn <- colnames(fit$BETA)
      getb <- function(x) if (x %in% bn) fit$BETA[, x] else rep(0, nrow(B))
      amx[, "E"] <- am[, "E"] + getb("typeE.row"); amx[, "M"] <- am[, "M"] + getb("typeM.row")
      bmx[, "E"] <- bm[, "E"] + getb("typeE.col"); bmx[, "M"] <- bm[, "M"] + getb("typeM.col")
    }
    dl <- list()
    for (t in c(types, "N2N")) {
      u <- substr(t, 1, 1); v <- substr(t, 3, 3)
      dl[[t]] <- bt(t) + amx[, u] + bmx[, v] - amx[, "N"] - bmx[, "N"]
      if (t != "N2N") { out <- cbind(out, dl[[t]]); colnames(out)[ncol(out)] <- paste0("delta_", t) }
    }
    out <- cbind(out,
                 cyclic = ((dl$E2M - dl$M2E) + (dl$M2N - dl$N2M) + (dl$N2E - dl$E2N)) / 6,
                 n2e_minus_e2n = dl$N2E - dl$E2N)
  }
  out
}

SPECS$types <- list(col = character(0), dyad = types)

# ---- runs ----------------------------------------------------------------------------------------------------------------
RUNS <- list(
  full_d1  = list(spec = "full",        seed = 2041),
  full_d2  = list(spec = "full",        seed = 2042),
  typ_d1   = list(spec = "full_typerc", seed = 2043),
  typ_d2   = list(spec = "full_typerc", seed = 2044),
  race_d1  = list(spec = "full_race",   seed = 2045),
  types_d1 = list(spec = "types",       seed = 2046))

# ---- fit -----------------------------------------------------------------------------------------------------------------
fit_file <- function(run) file.path(FITS, paste0(run, ".rds"))
fit_one <- function(run, ame_fun = AME_DIAG, nscan = CONFIG$nscan, burn = CONFIG$burn, odens = CONFIG$odens, save = TRUE) {
  r <- RUNS[[run]]
  s <- SPECS[[r$spec]]
  if (save && file.exists(fit_file(run))) return(sprintf("%s: exists", run))
  Y <- outcome(theta_main, CONFIG$floor)
  a <- list(Y = Y, family = "tob", R = 0, seed = r$seed, nscan = nscan, burn = burn, odens = odens, plot = FALSE,
            print = FALSE, Xdyad = XD[, , s$dyad, drop = FALSE])
  if (length(s$col)) a$Xcol <- XC[, s$col, drop = FALSE]
  if (length(s$row)) a$Xrow <- XR[, s$row, drop = FALSE]
  if ("gof" %in% names(formals(ame_fun))) a$gof <- FALSE
  t0 <- Sys.time()
  fit <- tryCatch(do.call(ame_fun, a), error = function(e) e)
  if (inherits(fit, "error")) return(sprintf("%s: FAILED: %s", run, conditionMessage(fit)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit$settings <- list(run = run, spec = r$spec, seed = r$seed, init = "amen", diagonal = "redrawn", nscan = nscan,
                       burn = burn, odens = odens, minutes = el)
  if (!save) return(fit)
  saveRDS(fit, fit_file(run))
  sprintf("%s: done in %.1f minutes", run, el)
}

if (mode == "check") {
  # Three saved iterations of the adjusted model, with amen's tobit update unchanged and with the diagonal redrawn.
  # Unchanged, the diagonal of Z should stay at its starting value, the mean outcome plus the row and column means.
  Y0 <- outcome(theta_main, CONFIG$floor)
  start_diag <- mean(Y0, na.rm = TRUE) + rowMeans(Y0, na.rm = TRUE) + colMeans(Y0, na.rm = TRUE)
  for (v in c("unchanged", "redrawn")) {
    f <- fit_one("full_d1", ame_fun = if (v == "unchanged") AME_ORIG else AME_DIAG, nscan = 3, burn = 0, odens = 1,
                 save = FALSE)
    if (is.character(f)) stop(f, call. = FALSE)
    zdg <- f$ZDIAG
    if (is.null(zdg) || nrow(zdg) < 2) stop("The diagonal of Z was not recorded.", call. = FALSE)
    say(paste0("Diagonal %s: %d saved draws; largest change of a tract between draws %.4f; mean %.2f; ",
               "largest distance from the starting values %.4f"),
        v, nrow(zdg), max(abs(apply(zdg, 2, diff))), mean(zdg), max(abs(sweep(zdg, 2, start_diag))))
  }
  say("Mean of the starting values of the diagonal: %.2f. Mean outcome of pairs of two different tracts: %.2f.",
      mean(start_diag), mean(Y0, na.rm = TRUE))
  say("Check finished. If the diagonal stays at its starting values when unchanged and moves when redrawn, run the fit step.")
  quit(save = "no")
}

if (mode == "fit") {
  workers <- if (length(args) >= 2) as.integer(args[2]) else 6L
  todo <- names(RUNS)[!file.exists(sapply(names(RUNS), fit_file))]
  say("%d runs to fit, %d workers, started %s", length(todo), workers, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(todo, function(r) { m <- fit_one(r); message(m); m }, mc.cores = workers, mc.preschedule = FALSE)
  say("%s", paste(unlist(res), collapse = "\n"))
  quit(save = "no")
}

# ---- summary -------------------------------------------------------------------------------------------------------------
KEY <- c("psi_EN", "psi_MN", "psi_EM", "delta_E2N", "delta_N2E", "delta_E2E", "n2e_minus_e2n", "dist", "comm",
         "va", "cab", "vb", "rho", "ve")
Y_SUM <- outcome(theta_main, CONFIG$floor)
loglik_at_means <- function(fit) {
  # tobit log-likelihood at the posterior means of the linear predictor and of the residual variance (the dyadic
  # correlation is left out, the same way for every fit)
  EZ <- fit$EZ
  s <- sqrt(mean(fit$VC[, "ve"]))
  obs <- !is.na(Y_SUM) & Y_SUM > 0; cen <- !is.na(Y_SUM) & Y_SUM == 0
  sum(dnorm(Y_SUM[obs], EZ[obs], s, log = TRUE)) + sum(pnorm(0, EZ[cen], s, log.p = TRUE))
}
type_means <- function(A, drop) {
  if (is.null(A)) return(c(E = NA_real_, M = NA_real_, N = NA_real_))
  A <- A[(drop + 1):nrow(A), , drop = FALSE]
  sapply(c("E", "M", "N"), function(g) mean(A[, lab == g]))
}
summarize_fit <- function(run, fit, drop = 100) {
  dall <- draws_of(fit, lab)
  d <- dall[(drop + 1):nrow(dall), , drop = FALSE]
  am <- type_means(fit$ADRAWS, drop); bm <- type_means(fit$BDRAWS, drop)
  keys <- intersect(KEY, colnames(d))
  mc <- coda::mcmc(d[, keys, drop = FALSE])
  gz <- tryCatch(as.numeric(coda::geweke.diag(mc)$z), error = function(e) rep(NA_real_, length(keys)))
  es <- tryCatch(as.numeric(coda::effectiveSize(mc)), error = function(e) rep(NA_real_, length(keys)))
  st <- fit$settings
  init <- if (is.null(st$init)) "amen" else st$init
  rows <- data.frame(run = run, init = init, parameter = keys, mean = colMeans(d[, keys, drop = FALSE]),
                     lo = apply(d[, keys, drop = FALSE], 2, quantile, 0.025),
                     hi = apply(d[, keys, drop = FALSE], 2, quantile, 0.975), ess = es, geweke_z = gz, row.names = NULL)
  extra <- data.frame(run = run, init = init,
                      parameter = c(paste0("abar_", names(am)), paste0("bbar_", names(bm)), "loglik_at_means",
                                    "start_psi_EN", "used_init"),
                      mean = c(am, bm, tryCatch(loglik_at_means(fit), error = function(e) NA_real_),
                               if (is.null(st$init_psi_EN)) NA_real_ else st$init_psi_EN,
                               if (is.null(fit$used_init)) NA_real_ else as.numeric(fit$used_init)),
                      lo = NA_real_, hi = NA_real_, ess = NA_real_, geweke_z = NA_real_, row.names = NULL)
  nb <- floor(nrow(dall) / 10)
  blocks <- data.frame(run = run, block = 1:10,
                       psi_EN = sapply(1:10, function(k) mean(dall[(nb * (k - 1) + 1):(nb * k), "psi_EN"])))
  list(rows = rbind(rows, extra), blocks = blocks, draws = d)
}

KEY <- c(KEY, "race")
EXISTING <- list(paper_full  = file.path(Q, "ame", "fits", "model6_tob.rds"),
                 paper_typ   = file.path(Q, "review5", "fits", "typ_6.rds"),
                 paper_race  = file.path(Q, "ame", "rev12", "m10.rds"),
                 paper_types = file.path(Q, "ame", "fits", "model5_tob.rds"))
start_diag <- mean(Y_SUM, na.rm = TRUE) + rowMeans(Y_SUM, na.rm = TRUE) + colMeans(Y_SUM, na.rm = TRUE)

all_runs <- c(EXISTING, setNames(as.list(sapply(names(RUNS), fit_file)), names(RUNS)))
res <- list(); draws <- list(); zdiag <- list()
for (run in names(all_runs)) {
  f <- all_runs[[run]]
  if (!file.exists(f)) { say("%s: no fit", run); next }
  fit <- readRDS(f)
  s <- summarize_fit(run, fit)
  res[[run]] <- s$rows; draws[[run]] <- s$draws
  if (!is.null(fit$ZDIAG) && nrow(fit$ZDIAG) > 100) zdiag[[run]] <- mean(fit$ZDIAG[-(1:100), , drop = FALSE])
  rm(fit)
}
if (!length(res)) stop("No fits to summarize.", call. = FALSE)
S <- do.call(rbind, res)
write.csv(S, file.path(OUT, "diag_refit_summary.csv"), row.names = FALSE)

# R-hat over chains. With the diagonal redrawn, the two parametrizations of the adjusted model have the same posterior for
# these quantities, so R-hat over the four chains of full_d* and typ_d* should be near 1.
SHARED <- c("psi_EN", "psi_MN", "psi_EM", "delta_E2N", "delta_N2E", "delta_E2E", "va", "vb", "ve")
GROUPS <- list(redrawn_full   = c("full_d1", "full_d2"),
               redrawn_typ    = c("typ_d1", "typ_d2"),
               redrawn_both   = c("full_d1", "full_d2", "typ_d1", "typ_d2"),
               unchanged_both = c("paper_full", "paper_typ"))
rh <- list()
for (gname in names(GROUPS)) {
  runs <- intersect(GROUPS[[gname]], names(draws))
  if (length(runs) < 2) next
  pars <- intersect(SHARED, Reduce(intersect, lapply(draws[runs], colnames)))
  m <- min(sapply(draws[runs], nrow))
  ml <- coda::mcmc.list(lapply(draws[runs], function(x) coda::mcmc(x[seq_len(m), pars, drop = FALSE])))
  g <- tryCatch(coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf, error = function(e) NULL)
  if (is.null(g)) { say("%s: R-hat could not be computed", gname); next }
  rh[[gname]] <- data.frame(group = gname, chains = length(runs), parameter = rownames(g), rhat = g[, 1],
                            rhat_upper = g[, 2], row.names = NULL)
}
RH <- if (length(rh)) do.call(rbind, rh) else NULL
if (!is.null(RH)) write.csv(RH, file.path(OUT, "diag_refit_rhat.csv"), row.names = FALSE)

# printed summary
col_of <- function(p) sapply(names(res), function(r) {
  x <- S$mean[S$run == r & S$parameter == p]
  if (length(x)) x[1] else NA_real_
})
ci_of <- function(p) sapply(names(res), function(r) {
  k <- S$run == r & S$parameter == p
  if (!any(k)) return("")
  sprintf("%.2f [%.2f, %.2f]", S$mean[k][1], S$lo[k][1], S$hi[k][1])
})
redrawn <- names(res) %in% names(RUNS)
tab <- data.frame(run = names(res), diagonal = ifelse(redrawn, "redrawn", "unchanged"),
                  psi_EN = round(col_of("psi_EN"), 3), psi_MN = round(col_of("psi_MN"), 3),
                  psi_EM = round(col_of("psi_EM"), 3), E2N = round(col_of("delta_E2N"), 3),
                  N2E = round(col_of("delta_N2E"), 3), dist = round(col_of("dist"), 3), race = round(col_of("race"), 3),
                  va = round(col_of("va"), 2), vb = round(col_of("vb"), 2), ve = round(col_of("ve"), 3),
                  abar_N = round(col_of("abar_N"), 2), bbar_N = round(col_of("bbar_N"), 2),
                  diag_Z = round(sapply(names(res), function(r) if (is.null(zdiag[[r]])) NA_real_ else zdiag[[r]]), 2),
                  row.names = NULL)
tab2 <- data.frame(run = names(res), diagonal = ifelse(redrawn, "redrawn", "unchanged"), psi_EN = ci_of("psi_EN"),
                   psi_MN = ci_of("psi_MN"), psi_EM = ci_of("psi_EM"), row.names = NULL)
rh_lines <- if (is.null(RH)) character(0) else {
  k <- RH$parameter %in% c("psi_EN", "psi_MN", "psi_EM", "va", "vb")
  with(RH[k, ], sprintf("R-hat of %s, %s (%d chains): %.3f", parameter, group, chains, rhat))
}
report <- c(sprintf("Summary: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
            sprintf("%s; amen %s; coda %s", R.version.string, as.character(utils::packageVersion("amen")),
                    as.character(utils::packageVersion("coda"))),
            "",
            "Posterior means over samples 101-1000. diagonal: unchanged = amen's tobit update, as in the paper (the diagonal",
            sprintf("of Z stays at its starting values, mean %.2f); redrawn = drawn at every iteration (diag_Z: its mean).",
                    mean(start_diag)),
            capture.output(print(tab, row.names = FALSE)),
            "", "Log odds ratios: posterior means and 95% intervals",
            capture.output(print(tab2, row.names = FALSE)),
            "",
            "Fixed-effects tobit (pairs of two different tracts only): adjusted psi_EN 0.53, psi_MN 0.28, psi_EM -0.08;",
            "race-adjusted psi_EN 0.03, psi_MN 0.11, psi_EM -0.22.",
            "", rh_lines)
writeLines(report)
writeLines(report, file.path(OUT, "diag_refit_info.txt"))
say("Wrote diag_refit_summary.csv, diag_refit_rhat.csv, diag_refit_info.txt in %s", OUT)
