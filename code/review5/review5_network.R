# review5_network.R
# Network regressions asked for by review 5 (models of Eqs 3 to 5 of the paper, fitted with amen 1.4.5):
#   jk6_01..jk6_40   model (6) with the tracts of one spatial cluster left out (delete-one-cluster jackknife over the
#   jkr_01..jkr_40   40 clusters of S2 Table Q), and the same for model (6) with the racial and ethnic dissimilarity
#   f7_6, f5_6, f4_6 model (6) with censoring floors of 1e-7, 1e-5 and 1e-4 instead of 1e-6
#   fo_6             model (6) with a floor for each origin tract equal to what one 45-second interval of a device with
#                    the median 9.1 hours of assigned time adds to the relational strength of that tract
#   (the same four with the dissimilarity: f7_r, f5_r, f4_r, fo_r)
#   spl_6, spl_r     natural cubic spline in log distance with 4 degrees of freedom in place of log distance
#   dif_6, dif_r     the absolute differences in log income and log density between the two tracts added
#   g0_6, r1_6, r2_6 model (6) with multiplicative effects of rank 0, 1 and 2, with goodness-of-fit statistics
#   r1_r, r2_r       model (6) with the dissimilarity, multiplicative effects of rank 1 and 2, goodness of fit
#   ps_6, pw_6       model (6) with a stronger and a weaker prior (g-prior of about 3 pairs and 1/500 of a pair,
#                    Wishart prior of the tract effects with the weight of 40 and 2 tracts)
#   t20_6, t120_6    model (6) with relational strengths from gap thresholds of 20 and 120 minutes
#   t20_r, t120_r    the same with the dissimilarity
#   typ_6            model (6) with the type of the tract as a row and column covariate, so that the tract effects
#                    describe variation within types
#   r_s2, r_s3, r_s4 three more chains of model (6) with the dissimilarity (the first chain is m10 of revision 12)
#
# Run from a terminal, in the repository folder. The first line fits every run that has no fit yet, 20 at a time;
# fits that exist are skipped, so the command can be repeated after an interruption. The second line summarizes.
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript code/review5/review5_network.R fit all 20
#   Rscript code/review5/review5_network.R summary
# Other forms:  ... fit jackknife 20   |   ... fit sensitivity 20   |   ... fit f5_6 spl_6 4   |   ... list
# With AME_DIAG=1 in the environment, as in
#   AME_DIAG=1 Rscript code/review5/review5_network.R ...
# the fits redraw the diagonal of the latent matrix at every iteration (see the change to amen::ame below), and the
# fits and outputs go to diag/ under the private folder and under Analysis, so the earlier ones are kept.
# code/run_diag_refits.sh runs every such fit.
# Each fit takes about 20 to 60 minutes (longer with multiplicative effects). Memory: about 0.3 GB per worker.
# Needs the amen and coda packages:  install.packages(c("amen", "coda"))
#
# Inputs
#   ~/safegraph2_data/derived/ame/theta_397.csv                 relational strengths (gap threshold 60 min)
#   ~/safegraph2_data/derived/review5/theta_397_cpt20.csv       the same with 20 and 120 minutes
#   ~/safegraph2_data/derived/review5/theta_397_cpt120.csv
#   ~/safegraph2_data/derived/ame/rev12/m10.rds                 first chain of model (6) with dissimilarity
#   Analysis/ame/inputs/nodal_covariates.csv, Analysis/ame/inputs/dyadic_covariates.csv.gz
#   Analysis/sensitivity/review5/inputs/tracts_review5.csv                  spatial clusters, coordinates, devices
#   Analysis/sensitivity/review5/inputs/dyads_review5.csv.gz                pair differences in income and density
#   Data/acs/B03002_acs5_2019_tracts_53033.csv                              race by Hispanic origin
# Outputs
#   ~/safegraph2_data/derived/review5/fits/<run>.rds            fits (outside Dropbox)
#   Analysis/sensitivity/review5/network_summaries.csv    medians, 95% intervals, ESS and Geweke z of every parameter,
#                                                         contrast, log odds ratio and cyclic asymmetry, by run
#   Analysis/sensitivity/review5/network_jackknife.csv    jackknife estimates, standard errors and 95% intervals
#   Analysis/sensitivity/review5/network_gof.csv          goodness-of-fit statistics, observed and posterior predictive
#   Analysis/sensitivity/review5/network_moran.csv        Moran's I of the tract effects, with type means removed
#   Analysis/sensitivity/review5/network_rhat.csv         R-hat over the four chains of model (6) with dissimilarity
#   Analysis/sensitivity/review5/network_run_info.txt

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R5_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor   = 1e-6,
  nscan   = 10000,
  burn    = 1000,
  odens   = 10,
  seed    = 2026,
  visit_seconds = 45,          # one typical interval between pings (S2 Fig A)
  median_hours  = 9.1          # median hours of assigned time per device
)

# ---- runs --------------------------------------------------------------------------------------------------------------
RUNS <- list()
for (g in 1:40) {
  RUNS[[sprintf("jk6_%02d", g)]] <- list(spec = "full", drop = g, group = "jackknife")
  RUNS[[sprintf("jkr_%02d", g)]] <- list(spec = "full_race", drop = g, group = "jackknife")
}
for (s in c("6", "r")) {
  sp <- if (s == "6") "full" else "full_race"
  RUNS[[paste0("f7_", s)]] <- list(spec = sp, floor = 1e-7, group = "sensitivity")
  RUNS[[paste0("f5_", s)]] <- list(spec = sp, floor = 1e-5, group = "sensitivity")
  RUNS[[paste0("f4_", s)]] <- list(spec = sp, floor = 1e-4, group = "sensitivity")
  RUNS[[paste0("fo_", s)]] <- list(spec = sp, floor = "origin", group = "sensitivity")
  RUNS[[paste0("spl_", s)]] <- list(spec = paste0(sp, "_spline"), group = "sensitivity")
  RUNS[[paste0("dif_", s)]] <- list(spec = paste0(sp, "_diff"), group = "sensitivity")
  RUNS[[paste0("r1_", s)]] <- list(spec = sp, R = 1, gof = TRUE, group = "sensitivity")
  RUNS[[paste0("r2_", s)]] <- list(spec = sp, R = 2, gof = TRUE, group = "sensitivity")
  RUNS[[paste0("t20_", s)]] <- list(spec = sp, theta = "cpt20", group = "sensitivity")
  RUNS[[paste0("t120_", s)]] <- list(spec = sp, theta = "cpt120", group = "sensitivity")
}
RUNS[["g0_6"]] <- list(spec = "full", R = 0, gof = TRUE, group = "sensitivity")
RUNS[["g0_r"]] <- list(spec = "full_race", R = 0, gof = TRUE, group = "sensitivity")
RUNS[["ps_6"]] <- list(spec = "full", prior = "strong", group = "sensitivity")
RUNS[["pw_6"]] <- list(spec = "full", prior = "weak", group = "sensitivity")
RUNS[["typ_6"]] <- list(spec = "full_typerc", group = "sensitivity")
for (k in 2:4) RUNS[[sprintf("r_s%d", k)]] <- list(spec = "full_race", seed = 2025 + k, group = "chains")

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- "list"
mode <- args[1]
if (mode == "list") {
  cat(sprintf("%-8s %-20s %s\n", names(RUNS), sapply(RUNS, `[[`, "spec"), sapply(RUNS, `[[`, "group")), sep = "")
  quit(save = "no")
}
if (!mode %in% c("fit", "summary")) stop("Use: fit <runs|all|jackknife|sensitivity|chains> <workers>, summary, or list", call. = FALSE)

for (p in c("amen", "coda", "parallel", "splines")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the ", p, " package first: install.packages(\"", p, "\")", call. = FALSE)
}
P <- CONFIG$project
Q <- CONFIG$private
OUT <- file.path(P, "Analysis", "sensitivity", "review5")                # inputs in OUT/inputs
# With AME_DIAG=1 the diagonal of Z is redrawn at every iteration (see the change to amen::ame below), and the fits
# and summaries go to diag/ under the private folder and under Analysis.
DIAG <- Sys.getenv("AME_DIAG") == "1"
QR <- if (DIAG) file.path(Q, "diag") else Q
RES <- if (DIAG) file.path(P, "Analysis", "diag", "sensitivity", "review5") else OUT
FITS <- file.path(QR, "review5", "fits")
for (d in c(OUT, RES, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(FITS))) stop("The fits must stay outside Dropbox.", call. = FALSE)
say <- function(...) message(sprintf(...))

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
src <- patch_line(src, "^\\s*class\\(fit\\)\\s*<-", before = "fit$ADRAWS <- ADRAWS; fit$BDRAWS <- BDRAWS; ")
# With AME_DIAG=1 only: the tobit sampler treats the diagonal of Z as missing data. A tract paired with itself has no
# outcome, and amen's tobit update (rZ_tob_fc) never changes the diagonal of Z, which keeps its starting value (the mean
# outcome plus the row and column means of the tract) for the whole run and acts as fixed data. After every tobit update
# the diagonal is drawn from its model distribution, normal with mean diag(EZ) and variance s2 (1 + rho), as amen does for
# its normal family (code/review5/review5_diag_refit.R tests this change).
if (DIAG) src <- patch_line(src, "^\\s*Z\\s*<-\\s*rZ_tob_fc\\(",
                            after = "; diag(Z) <- rnorm(nrow(Z), diag(EZ), sqrt(s2 * (1 + rho)))")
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

# ---- fit ---------------------------------------------------------------------------------------------------------------
fit_file <- function(run) file.path(FITS, paste0(run, ".rds"))
fit_one <- function(run) {
  r <- RUNS[[run]]
  s <- SPECS[[r$spec]]
  if (file.exists(fit_file(run))) return(sprintf("%s: exists", run))
  theta <- if (is.null(r$theta)) theta_main else read_theta(file.path(Q, "review5", sprintf("theta_397_%s.csv", r$theta)))
  stopifnot(identical(rownames(theta), ids))
  fl <- if (is.null(r$floor)) CONFIG$floor else r$floor
  Y <- outcome(theta, fl)
  keep <- if (is.null(r$drop)) rep(TRUE, n) else clusters != (r$drop - 1)
  a <- list(Y = Y[keep, keep], family = "tob", R = if (is.null(r$R)) 0 else r$R,
            seed = if (is.null(r$seed)) CONFIG$seed else r$seed, nscan = CONFIG$nscan, burn = CONFIG$burn,
            odens = CONFIG$odens, plot = FALSE, print = FALSE, Xdyad = XD[keep, keep, s$dyad, drop = FALSE])
  if (length(s$col)) a$Xcol <- XC[keep, s$col, drop = FALSE]
  rowcov <- c(s$row, if (identical(fl, "origin")) "lfloor")
  if (length(rowcov)) a$Xrow <- XR[keep, rowcov, drop = FALSE]
  if ("gof" %in% names(formals(AME))) a$gof <- isTRUE(r$gof)
  if (!is.null(r$prior)) {
    if (!has_prior) return(sprintf("%s: skipped, this version of amen takes no prior argument", run))
    yv <- Y[keep, keep][!is.na(Y[keep, keep])]
    N <- length(yv)
    a$prior <- if (r$prior == "strong") list(g = 0.25 * N * var(yv), eta0 = 40, Sab0 = diag(2)) else
      list(g = 400 * N * var(yv), eta0 = 2, Sab0 = diag(2))
  }
  t0 <- Sys.time()
  fit <- tryCatch(do.call(AME, a), error = function(e) e)
  if (inherits(fit, "error")) return(sprintf("%s: FAILED: %s", run, conditionMessage(fit)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit$settings <- list(run = run, spec = r$spec, group = r$group, floor = fl, theta = if (is.null(r$theta)) "cpt60" else r$theta,
                       R = a$R, seed = a$seed, prior = r$prior, drop = r$drop, keep = keep, minutes = el,
                       dyad = s$dyad, col = s$col, row = rowcov, censored = mean(a$Y == 0, na.rm = TRUE))
  if (identical(r$group, "jackknife")) fit$EZ <- fit$YPM <- fit$UVPM <- NULL       # keep the jackknife fits small
  saveRDS(fit, fit_file(run))
  sprintf("%s: done in %.1f minutes", run, el)
}

if (mode == "fit") {
  sel <- args[-1]
  workers <- 1L
  if (length(sel) && grepl("^[0-9]+$", sel[length(sel)])) { workers <- as.integer(sel[length(sel)]); sel <- sel[-length(sel)] }
  if (!length(sel)) sel <- "all"
  runs <- character(0)
  for (x in sel) {
    if (x == "all") runs <- c(runs, names(RUNS))
    else if (x %in% c("jackknife", "sensitivity", "chains")) runs <- c(runs, names(RUNS)[sapply(RUNS, `[[`, "group") == x])
    else if (x %in% names(RUNS)) runs <- c(runs, x)
    else stop("Unknown run: ", x, call. = FALSE)
  }
  runs <- unique(runs)
  # the slowest fits first
  slow <- sapply(RUNS[runs], function(r) (if (is.null(r$R)) 0 else r$R) + isTRUE(r$gof))
  runs <- runs[order(-slow)]
  todo <- runs[!file.exists(sapply(runs, fit_file))]
  say("%d runs requested, %d to fit, %d workers, started %s", length(runs), length(todo), workers, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(todo, function(r) { m <- fit_one(r); message(m); m }, mc.cores = workers,
                            mc.preschedule = FALSE)
  say("%s", paste(unlist(res), collapse = "\n"))
  quit(save = "no")
}

# ---- summaries ---------------------------------------------------------------------------------------------------------
# Draws of the identified quantities: regression and variance parameters, the contrasts between each type of tract pair
# and native-to-native pairs (Eq 6 of the paper), the log odds ratios (Eq 7), and the cyclic asymmetry.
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
files <- list.files(FITS, pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("No fits found in ", FITS, call. = FALSE)
summ <- list(); jk <- list(); gofs <- list(); mor <- list(); chains <- list(); mins <- c()
coords <- cbind(trk$lon * cos(47.5 * pi / 180), trk$lat)
moran <- function(v, xy, k = 6, nperm = 999) {
  m <- length(v)
  dd <- as.matrix(dist(xy)); diag(dd) <- Inf
  nb <- t(apply(dd, 1, function(r) order(r)[1:k]))
  z <- v - mean(v)
  stat <- function(z) sum(z * sapply(seq_len(m), function(i) mean(z[nb[i, ]]))) / sum(z^2)
  I0 <- stat(z)
  set.seed(1)
  pr <- replicate(nperm, stat(sample(z)))
  c(I = I0, p = (1 + sum(pr >= I0)) / (nperm + 1))
}
for (f in files) {
  run <- sub("\\.rds$", "", basename(f))
  fit <- readRDS(f)
  st <- fit$settings
  keep <- if (is.null(st$keep)) rep(TRUE, n) else st$keep
  ch <- draws_of(fit, lab[keep])
  mins[run] <- if (is.null(st$minutes)) NA else st$minutes
  if (identical(st$group, "jackknife")) {
    cols <- intersect(c("psi_EN", "psi_MN", "psi_EM", "delta_E2N", "delta_N2E", "delta_E2E", "cyclic", "race", "dist"), colnames(ch))
    jk[[run]] <- data.frame(run = run, spec = st$spec, drop = st$drop, tracts = sum(keep), parameter = cols,
                            median = apply(ch[, cols, drop = FALSE], 2, median), row.names = NULL)
    next
  }
  mc <- coda::mcmc(ch)
  q <- apply(ch, 2, quantile, probs = c(0.5, 0.025, 0.975))
  gz <- tryCatch(coda::geweke.diag(mc)$z, error = function(e) rep(NA_real_, ncol(ch)))
  summ[[run]] <- data.frame(run = run, spec = st$spec, floor = as.character(st$floor), theta = st$theta, R = st$R,
                            prior = if (is.null(st$prior)) "default" else st$prior, censored = st$censored,
                            parameter = colnames(ch), median = q[1, ], lo = q[2, ], hi = q[3, ],
                            ess = as.numeric(coda::effectiveSize(mc)), geweke_z = as.numeric(gz), row.names = NULL)
  if (!is.null(fit$GOF)) {
    G <- fit$GOF
    gofs[[run]] <- data.frame(run = run, statistic = colnames(G), observed = G[1, ],
                              predictive_median = apply(G[-1, , drop = FALSE], 2, median),
                              predictive_lo = apply(G[-1, , drop = FALSE], 2, quantile, 0.025),
                              predictive_hi = apply(G[-1, , drop = FALSE], 2, quantile, 0.975),
                              share_above_observed = colMeans(G[-1, , drop = FALSE] >= matrix(G[1, ], nrow(G) - 1, ncol(G), byrow = TRUE)),
                              row.names = NULL)
  }
  if (!is.null(fit$APM) && sum(keep) == n) {
    for (eff in c("APM", "BPM")) {
      v <- fit[[eff]]
      v <- v - ave(v, lab)
      mi <- moran(v, coords)
      mor[[paste(run, eff)]] <- data.frame(run = run, effect = if (eff == "APM") "sender" else "receiver",
                                           moran_I = mi[["I"]], p_value = mi[["p"]])
    }
  }
}
# the first chain of model (6) with dissimilarity, from revision 12, joins the three new chains
m10 <- file.path(QR, "ame", "rev12", "m10.rds")
chain_files <- c(m10, file.path(FITS, sprintf("r_s%d.rds", 2:4)))
chain_files <- chain_files[file.exists(chain_files)]
if (length(chain_files) >= 2) {
  chs <- lapply(chain_files, function(f) draws_of(readRDS(f), lab))
  common <- Reduce(intersect, lapply(chs, colnames))
  ml <- coda::mcmc.list(lapply(chs, function(x) coda::mcmc(x[, common, drop = FALSE])))
  g <- coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf
  write.csv(data.frame(chains = length(chain_files), parameter = rownames(g), rhat = g[, 1], rhat_upper = g[, 2], row.names = NULL),
            file.path(RES, "network_rhat.csv"), row.names = FALSE)
  pooled <- do.call(rbind, lapply(chs, function(x) x[, common, drop = FALSE]))
  q <- apply(pooled, 2, quantile, probs = c(0.5, 0.025, 0.975))
  summ[["race_4chains"]] <- data.frame(run = "race_4chains", spec = "full_race", floor = "1e-06", theta = "cpt60", R = 0,
                                       prior = "default", censored = NA, parameter = common, median = q[1, ], lo = q[2, ],
                                       hi = q[3, ], ess = as.numeric(coda::effectiveSize(coda::mcmc(pooled))),
                                       geweke_z = NA, row.names = NULL)
}
if (length(summ)) write.csv(do.call(rbind, summ), file.path(RES, "network_summaries.csv"), row.names = FALSE)
if (length(gofs)) write.csv(do.call(rbind, gofs), file.path(RES, "network_gof.csv"), row.names = FALSE)
if (length(mor)) write.csv(do.call(rbind, mor), file.path(RES, "network_moran.csv"), row.names = FALSE)
if (length(jk)) {
  J <- do.call(rbind, jk)
  # full-data estimates: model (6) from the paper's fit, model (6) with dissimilarity from revision 12
  full_fits <- list(full = file.path(QR, "ame", "fits", "model6_tob.rds"), full_race = m10)
  rows <- list()
  for (sp in unique(J$spec)) {
    ff <- full_fits[[sp]]
    if (is.null(ff) || !file.exists(ff)) next
    chf <- draws_of(readRDS(ff), lab)
    for (pm in unique(J$parameter[J$spec == sp])) {
      v <- J$median[J$spec == sp & J$parameter == pm]
      G <- length(v)
      if (!(pm %in% colnames(chf))) next
      est <- median(chf[, pm])
      se <- sqrt((G - 1) / G * sum((v - mean(v))^2))
      tq <- qt(0.975, G - 1)
      rows[[paste(sp, pm)]] <- data.frame(spec = sp, parameter = pm, clusters_fitted = G, estimate = est,
                                          jackknife_se = se, lo = est - tq * se, hi = est + tq * se,
                                          leave_one_out_min = min(v), leave_one_out_max = max(v))
    }
  }
  write.csv(J, file.path(RES, "network_jackknife_replicates.csv"), row.names = FALSE)
  if (length(rows)) write.csv(do.call(rbind, rows), file.path(RES, "network_jackknife.csv"), row.names = FALSE)
}
info <- c(sprintf("Run finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
          sprintf("%s; amen %s; coda %s", R.version.string, as.character(utils::packageVersion("amen")),
                  as.character(utils::packageVersion("coda"))),
          "amen::ame tobit starting-value correction ('&&' to '&') applied, and draws of the tract effects kept",
          sprintf("diagonal of Z redrawn at every iteration (AME_DIAG=1): %s", DIAG),
          sprintf("prior argument available: %s", has_prior),
          sprintf("fits summarized: %d (%d jackknife)", length(files), length(jk)),
          sprintf("minutes: %s", paste(sprintf("%s %.1f", names(mins), mins), collapse = "; ")))
writeLines(info, file.path(RES, "network_run_info.txt"))
say("%s", paste(info, collapse = "\n"))
say("Wrote the summaries to %s", RES)
