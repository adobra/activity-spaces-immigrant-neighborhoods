# review5_typ_rerun.R
# Why the network regression with the types of tracts as row and column covariates (run typ_6 of review5_network.R)
# gave a posterior so different from that of the adjusted model of the paper (psi_EN 0.15 against 0.65), although the
# two parametrizations have the same likelihood: the types of pairs enter as eight dyadic indicators in the paper, and as
# row and column type indicators plus four interactions in typ_6. Nine fits of 21,000 iterations each (1,000 burn-in, one
# sample saved every 20 iterations, 1,000 samples):
#   typ_c1 .. typ_c4   types as row and column covariates, four chains from amen's starting values
#   typ_w1, typ_w2     the same model, started from the posterior means of the adjusted model of the paper, mapped to
#                      this parametrization (the same expected values of every pair)
#   main_w1, main_w2   the adjusted model of the paper, started from the posterior means of typ_6, mapped back
#   main_l1            the adjusted model of the paper, a longer chain from amen's starting values
# If the warm-started chains stay near their starting values, the sampler does not move between two regions of the
# posterior; if they move to the values of the other parametrization, the chains of one parametrization were stuck. The
# summary compares the posterior means of the log odds ratios and contrasts, the variances and type means of the tract
# effects, the residual variance, the log-likelihood at the posterior means, and psi_EN in blocks of 100 samples, for
# these nine fits, typ_6, and the four chains of the adjusted model of the paper (amen's starting values, seeds 2026-2029).
#
# Run from a terminal, in the repository folder:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review5/review5_typ_rerun.R check     # a few minutes: two-iteration fits that test the starting values
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript code/review5/review5_typ_rerun.R fit 9
#   Rscript code/review5/review5_typ_rerun.R summary
# The fit step takes about two hours with 9 workers; fits that exist are skipped, so it can be repeated after an
# interruption. Needs amen and coda.
# Inputs: as review5_network.R, and the fits
#   ~/safegraph2_data/derived/ame/fits/model6_tob.rds     adjusted model of the paper (first chain)
#   ~/safegraph2_data/derived/ame/rev12/m6s2.rds .. m6s4.rds   its other three chains (used if present)
#   ~/safegraph2_data/derived/review5/fits/typ_6.rds      types as row and column covariates (review 5)
# Outputs: fits in ~/safegraph2_data/derived/review5/fits_typ/ (outside Dropbox), and in
#   Analysis/sensitivity/review5/: typ_rerun_summary.csv, typ_rerun_blocks.csv, typ_rerun_rhat.csv, typ_rerun_info.txt

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R5_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor   = 1e-6,
  nscan   = 20000,             # twice the iterations of the fits of the paper
  burn    = 1000,
  odens   = 20,                # 1,000 saved samples, as in the fits of the paper
  seed    = 2026,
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
FITS <- file.path(Q, "review5", "fits_typ")
for (d in c(OUT, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(FITS))) stop("The fits must stay outside Dropbox.", call. = FALSE)
say <- function(...) message(sprintf(...))
MAIN_FIT <- file.path(Q, "ame", "fits", "model6_tob.rds")
TYP_FIT <- file.path(Q, "review5", "fits", "typ_6.rds")
for (f in c(MAIN_FIT, TYP_FIT)) if (!file.exists(f)) stop("Missing fit: ", f, call. = FALSE)

# ---- the local copy of amen::ame used for the paper ---------------------------------------------------------------------
# It corrects a condition in the tobit starting values that current versions of R reject ('&&' on a vector), and keeps
# the sender and receiver effects of every saved draw. The model and the sampler are those of amen.
src <- deparse(amen::ame, width.cutoff = 500L)
src <- gsub("!is\\.na\\(Z\\)\\s*&&\\s*Z\\s*<\\s*0", "!is.na(Z) & Z < 0", src)
patch_line <- function(src, pattern, before = "", after = "") {
  i <- grep(pattern, src)
  if (length(i) != 1) stop("Could not patch amen::ame: '", pattern, "' found ", length(i), " times.", call. = FALSE)
  src[i] <- paste0(before, src[i], after)
  src
}
src <- patch_line(src, "^\\s*APS\\s*<-\\s*BPS\\s*<-", after = "; ADRAWS <- NULL; BDRAWS <- NULL")
src <- patch_line(src, "^\\s*APS\\s*<-\\s*APS\\s*\\+\\s*a\\s*$", after = "; ADRAWS <- rbind(ADRAWS, a); BDRAWS <- rbind(BDRAWS, b)")
src <- patch_line(src, "^\\s*class\\(fit\\)\\s*<-",
                  before = "fit$ADRAWS <- ADRAWS; fit$BDRAWS <- BDRAWS; fit$used_init <- exists('.I', inherits = FALSE); ")
# Starting values: when a list .INIT exists in the global environment, it replaces amen's starting values of the
# coefficients, the sender and receiver effects, the residual variance, the dyadic correlation, and the covariance of the
# tract effects (Z is drawn from them at the first iteration). fit$used_init records whether this happened.
src <- patch_line(src, "^\\s*APS\\s*<-\\s*BPS\\s*<-", before = paste0(
  "if (exists('.INIT', envir = globalenv())) { .I <- get('.INIT', envir = globalenv()); .nb <- dimnames(X)[[3]]; ",
  "if (!all(.nb %in% names(.I$beta))) stop('starting values lack: ', paste(setdiff(.nb, names(.I$beta)), collapse = ', ')); ",
  "beta <- unname(.I$beta[.nb]); a <- .I$a; b <- .I$b; s2 <- .I$s2; rho <- .I$rho; Sab <- .I$Sab }; "))
AME <- eval(parse(text = src), envir = asNamespace("amen"))
has_prior <- "prior" %in% names(formals(AME)) && any(grepl("prior\\$g\\b", src, perl = TRUE)) &&
  any(grepl("prior\\$eta0", src, perl = TRUE))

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

# ---- runs ----------------------------------------------------------------------------------------------------------------
RUNS <- list(
  typ_c1 = list(spec = "full_typerc", seed = 2031), typ_c2 = list(spec = "full_typerc", seed = 2032),
  typ_c3 = list(spec = "full_typerc", seed = 2033), typ_c4 = list(spec = "full_typerc", seed = 2034),
  typ_w1 = list(spec = "full_typerc", seed = 2035, init = "from_main"),
  typ_w2 = list(spec = "full_typerc", seed = 2036, init = "from_main"),
  main_w1 = list(spec = "full", seed = 2037, init = "from_typ"),
  main_w2 = list(spec = "full", seed = 2038, init = "from_typ"),
  main_l1 = list(spec = "full", seed = 2039))

# ---- starting values that give every pair the same expected value in the other parametrization -----------------------
# Paper:  eta_jk = intercept + beta_[type(j,k)] + a_j + b_k + x'gamma       (beta_N2N = 0)
# typ_6:  eta_jk = mu + r_[type j] + c_[type k] + lambda_[type(j,k)] + a_j + b_k + x'gamma   (r_N = c_N = 0, lambda = 0
#         for pairs with a native tract)
OTHER <- c("land.col", "dens.col", "mhi.col", "transit.col", "dist.dyad", "comm.dyad")
vc_init <- function(fit) {
  VC <- colMeans(fit$VC)
  list(s2 = VC[["ve"]], rho = VC[["rho"]], Sab = matrix(c(VC[["va"]], VC[["cab"]], VC[["cab"]], VC[["vb"]]), 2, 2))
}
init_typ_from_main <- function(fit) {
  B <- colMeans(fit$BETA)
  g <- function(x) if (x %in% names(B)) B[[x]] else 0
  a <- as.vector(fit$APM); b <- as.vector(fit$BPM)
  am <- sapply(c("E", "M", "N"), function(t) mean(a[lab == t]))
  bm <- sapply(c("E", "M", "N"), function(t) mean(b[lab == t]))
  L <- function(u, v) (if (u == "N" && v == "N") 0 else g(paste0(u, "2", v, ".dyad"))) + am[[u]] + bm[[v]]
  lam <- function(u, v) L(u, v) - L(u, "N") - L("N", v) + L("N", "N")
  beta <- c(intercept = g("intercept") + L("N", "N"),
            typeE.row = L("E", "N") - L("N", "N"), typeM.row = L("M", "N") - L("N", "N"),
            typeE.col = L("N", "E") - L("N", "N"), typeM.col = L("N", "M") - L("N", "N"),
            E2E.dyad = lam("E", "E"), E2M.dyad = lam("E", "M"), M2E.dyad = lam("M", "E"), M2M.dyad = lam("M", "M"))
  for (x in OTHER) beta[[x]] <- g(x)
  c(list(beta = beta, a = unname(a - am[lab]), b = unname(b - bm[lab])), vc_init(fit))
}
init_main_from_typ <- function(fit) {
  B <- colMeans(fit$BETA)
  g <- function(x) if (x %in% names(B)) B[[x]] else 0
  r <- c(E = g("typeE.row"), M = g("typeM.row"), N = 0)
  cc <- c(E = g("typeE.col"), M = g("typeM.col"), N = 0)
  lam <- function(u, v) if (u == "N" || v == "N") 0 else g(paste0(u, "2", v, ".dyad"))
  beta <- c(intercept = g("intercept"))
  for (t in types) { u <- substr(t, 1, 1); v <- substr(t, 3, 3); beta[[paste0(t, ".dyad")]] <- r[[u]] + cc[[v]] + lam(u, v) }
  for (x in OTHER) beta[[x]] <- g(x)
  c(list(beta = beta, a = as.vector(fit$APM), b = as.vector(fit$BPM)), vc_init(fit))
}
psi_of_init <- function(init) {
  B <- init$beta
  g <- function(x) if (x %in% names(B)) B[[x]] else 0
  g("E2E.dyad") - g("E2N.dyad") - g("N2E.dyad")
}

# ---- fit -----------------------------------------------------------------------------------------------------------------
fit_file <- function(run) file.path(FITS, paste0(run, ".rds"))
fit_one <- function(run, nscan = CONFIG$nscan, burn = CONFIG$burn, odens = CONFIG$odens, save = TRUE) {
  r <- RUNS[[run]]
  s <- SPECS[[r$spec]]
  if (save && file.exists(fit_file(run))) return(sprintf("%s: exists", run))
  Y <- outcome(theta_main, CONFIG$floor)
  a <- list(Y = Y, family = "tob", R = 0, seed = r$seed, nscan = nscan, burn = burn, odens = odens, plot = FALSE,
            print = FALSE, Xdyad = XD[, , s$dyad, drop = FALSE])
  if (length(s$col)) a$Xcol <- XC[, s$col, drop = FALSE]
  if (length(s$row)) a$Xrow <- XR[, s$row, drop = FALSE]
  if ("gof" %in% names(formals(AME))) a$gof <- FALSE
  if (exists(".INIT", envir = globalenv())) rm(".INIT", envir = globalenv())
  init_psi <- NA
  if (!is.null(r$init)) {
    init <- if (r$init == "from_main") init_typ_from_main(readRDS(MAIN_FIT)) else init_main_from_typ(readRDS(TYP_FIT))
    init_psi <- psi_of_init(init)
    assign(".INIT", init, envir = globalenv())
  }
  t0 <- Sys.time()
  fit <- tryCatch(do.call(AME, a), error = function(e) e)
  if (exists(".INIT", envir = globalenv())) rm(".INIT", envir = globalenv())
  if (inherits(fit, "error")) return(sprintf("%s: FAILED: %s", run, conditionMessage(fit)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit$settings <- list(run = run, spec = r$spec, seed = r$seed, init = if (is.null(r$init)) "amen" else r$init,
                       init_psi_EN = init_psi, nscan = nscan, burn = burn, odens = odens, minutes = el)
  if (!save) return(fit)
  saveRDS(fit, fit_file(run))
  sprintf("%s: done in %.1f minutes", run, el)
}

if (mode == "check") {
  # two saved iterations from the warm starts: the first draws of psi_EN should be near the starting values
  for (run in c("typ_w1", "main_w1")) {
    f <- fit_one(run, nscan = 2, burn = 0, odens = 1, save = FALSE)
    if (is.character(f)) stop(f, call. = FALSE)
    d <- draws_of(f, lab)
    say("%s: starting values used %s; starting psi_EN %.3f, first two draws %s; tract-effect variances %s", run,
        if (isTRUE(f$used_init)) "yes" else "NO", f$settings$init_psi_EN,
        paste(sprintf("%.3f", d[, "psi_EN"]), collapse = ", "),
        paste(sprintf("%.2f", colMeans(f$VC[, c("va", "vb"), drop = FALSE])), collapse = ", "))
  }
  say("Check finished. If the starting values were used and the first draws are near them, run the fit step.")
  quit(save = "no")
}

if (mode == "fit") {
  workers <- if (length(args) >= 2) as.integer(args[2]) else 9L
  todo <- names(RUNS)[!file.exists(sapply(names(RUNS), fit_file))]
  say("%d runs to fit, %d workers, started %s", length(todo), workers, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(todo, function(r) { m <- fit_one(r); message(m); m }, mc.cores = workers, mc.preschedule = FALSE)
  say("%s", paste(unlist(res), collapse = "\n"))
  quit(save = "no")
}

# ---- summary -------------------------------------------------------------------------------------------------------------
EXISTING <- list(paper_main = MAIN_FIT,
                 paper_s2 = file.path(Q, "ame", "rev12", "m6s2.rds"),
                 paper_s3 = file.path(Q, "ame", "rev12", "m6s3.rds"),
                 paper_s4 = file.path(Q, "ame", "rev12", "m6s4.rds"),
                 typ_6 = TYP_FIT)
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

all_runs <- c(EXISTING, setNames(as.list(sapply(names(RUNS), fit_file)), names(RUNS)))
res <- list(); blocks <- list(); draws <- list()
for (run in names(all_runs)) {
  f <- all_runs[[run]]
  if (!file.exists(f)) { say("%s: no fit yet", run); next }
  s <- summarize_fit(run, readRDS(f))
  res[[run]] <- s$rows; blocks[[run]] <- s$blocks; draws[[run]] <- s$draws
}
if (!length(res)) stop("No fits to summarize.", call. = FALSE)
S <- do.call(rbind, res)
write.csv(S, file.path(OUT, "typ_rerun_summary.csv"), row.names = FALSE)
B <- do.call(rbind, blocks)
write.csv(B, file.path(OUT, "typ_rerun_blocks.csv"), row.names = FALSE)

# R-hat (Gelman-Rubin) within each parametrization, and over both. The two have the same posterior for the log odds
# ratios, the contrasts, the variances of the tract effects (in both, the type means enter through coefficients with
# diffuse priors) and the residual variance, so all of these should agree at convergence.
SHARED <- c("psi_EN", "psi_MN", "psi_EM", "delta_E2N", "delta_N2E", "delta_E2E", "va", "vb", "ve")
GROUPS <- list(
  typ_amen = list(runs = c("typ_6", "typ_c1", "typ_c2", "typ_c3", "typ_c4"), pars = SHARED),
  typ_all  = list(runs = c("typ_6", "typ_c1", "typ_c2", "typ_c3", "typ_c4", "typ_w1", "typ_w2"), pars = SHARED),
  main_all = list(runs = c("paper_main", "paper_s2", "paper_s3", "paper_s4", "main_l1", "main_w1", "main_w2"),
                  pars = SHARED),
  both     = list(runs = names(all_runs), pars = SHARED))
rh <- list()
for (gname in names(GROUPS)) {
  runs <- intersect(GROUPS[[gname]]$runs, names(draws))
  if (length(runs) < 2) next
  pars <- intersect(GROUPS[[gname]]$pars, Reduce(intersect, lapply(draws[runs], colnames)))
  m <- min(sapply(draws[runs], nrow))
  ml <- coda::mcmc.list(lapply(draws[runs], function(x) coda::mcmc(x[seq_len(m), pars, drop = FALSE])))
  g <- tryCatch(coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf, error = function(e) NULL)
  if (is.null(g)) { say("%s: R-hat could not be computed", gname); next }
  rh[[gname]] <- data.frame(group = gname, chains = length(runs), parameter = rownames(g), rhat = g[, 1],
                            rhat_upper = g[, 2], row.names = NULL)
}
RH <- if (length(rh)) do.call(rbind, rh) else NULL
if (!is.null(RH)) write.csv(RH, file.path(OUT, "typ_rerun_rhat.csv"), row.names = FALSE)

# printed summary: one row per fit, psi_EN by blocks of 100 samples, and R-hat of psi_EN by group
col_of <- function(p) sapply(names(res), function(r) {
  x <- S$mean[S$run == r & S$parameter == p]
  if (length(x)) x[1] else NA_real_
})
tab <- data.frame(run = names(res), start = sapply(res, function(x) x$init[1]), used_start = col_of("used_init"),
                  start_psi_EN = round(col_of("start_psi_EN"), 3), psi_EN = round(col_of("psi_EN"), 3),
                  psi_MN = round(col_of("psi_MN"), 3), va = round(col_of("va"), 2), vb = round(col_of("vb"), 2),
                  ve = round(col_of("ve"), 3), loglik = round(col_of("loglik_at_means"), 1), row.names = NULL)
blk <- t(sapply(names(blocks), function(r) round(blocks[[r]]$psi_EN, 2)))
colnames(blk) <- paste0("b", 1:10)
rh_psi <- if (is.null(RH)) character(0) else with(RH[RH$parameter == "psi_EN", ],
  sprintf("R-hat of psi_EN, %s (%d chains): %.3f (upper %.3f)", group, chains, rhat, rhat_upper))
report <- c(sprintf("Summary: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
            sprintf("%s; amen %s; coda %s", R.version.string, as.character(utils::packageVersion("amen")),
                    as.character(utils::packageVersion("coda"))),
            "", "Posterior means over samples 101-1000 (start: amen = amen's starting values, from_main / from_typ = warm start)",
            capture.output(print(tab, row.names = FALSE)),
            "", "psi_EN by blocks of 100 samples (b1 = samples 1-100)",
            capture.output(print(blk)),
            "", rh_psi)
writeLines(report)
writeLines(report, file.path(OUT, "typ_rerun_info.txt"))
say("Wrote typ_rerun_summary.csv, typ_rerun_blocks.csv, typ_rerun_rhat.csv, typ_rerun_info.txt in %s", OUT)
