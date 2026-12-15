# ame_models_rev12.R
# Further fits of the network regression (S1 Appendix, Tables C to E):
#   m7  to m9   stepwise models for Hypotheses 3 to 6: the types of tract pairs, then distance (m7), commuting (m8),
#               and the median household income of the destination (m9); model (6) of the paper adds transit service,
#               land area, and density
#   m10         model (6) plus the racial and ethnic dissimilarity of the two tracts (dyadic covariate)
#   m5s2..m5s4  model (5) with three more seeds, for the Gelman-Rubin diagnostic (with the fit of ame_models.R)
#   m6s2..m6s4  model (6) with three more seeds
#   m5rrl, m6rrl  models (5) and (6) with amen's row-rank likelihood (family "rrl"), which uses only the order of the
#               relational strengths within each origin tract, so it needs no floor and no tobit censoring
#
# Run from a terminal (each fit takes from several minutes to about an hour; several can run at once in separate
# terminals):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/ame_models_rev12.R m7 m8 m9 m10
#   Rscript code/ame_models_rev12.R m6s2 m6s3 m6s4
#   Rscript code/ame_models_rev12.R m5s2 m5s3 m5s4
#   Rscript code/ame_models_rev12.R m5rrl m6rrl
#   Rscript code/ame_models_rev12.R summary
# The summary step reads every fit that exists and writes the summaries; it can be run at any time.
# With AME_DIAG=1 in the environment, as in
#   AME_DIAG=1 Rscript code/ame_models_rev12.R ...
# the fits redraw the diagonal of the latent matrix at every iteration (see the change to amen::ame below), and the
# fits and outputs go to diag/ under the private folder and under Analysis, so the earlier ones are kept.
# code/run_diag_refits.sh runs every such fit.
# It needs the amen and coda packages:  install.packages(c("amen", "coda"))
#
# Inputs (the same as ame_models.R)
#   ~/safegraph2_data/derived/ame/theta_397.csv
#   ~/safegraph2_data/derived/ame/fits/model5_tob.rds, model6_tob.rds   (first chains, from ame_models.R)
#   Analysis/ame/inputs/nodal_covariates.csv, Analysis/ame/inputs/dyadic_covariates.csv.gz
#   Data/acs/B03002_acs5_2019_tracts_53033.csv   (race by Hispanic origin, 2015-2019 ACS)
# Outputs
#   ~/safegraph2_data/derived/ame/rev12/<run>.rds   full fits (fitted tract-pair values: outside Dropbox)
#   Analysis/ame/rev12/posterior_summaries_rev12.csv   regression and variance parameters, contrasts between types of
#                                                      tract pairs and log odds ratios psi: median, 95% interval,
#                                                      effective sample size, Geweke z
#   Analysis/ame/rev12/gelman_rubin_rev12.csv          potential scale reduction factors (R-hat) for models (5), (6)
#   Analysis/ame/rev12/run_info_rev12.txt

CONFIG <- list(
  project = Sys.getenv("PROJECT_DIR", getwd()),                                        # Data/, Analysis/
  private = file.path(Sys.getenv("SAFEGRAPH_DIR", "~/safegraph2_data"), "derived", "ame"),  # theta_397.csv, fits
  floor   = 1e-6,
  nscan   = 10000,
  burn    = 1000,
  odens   = 10,
  seed    = 2026
)
RUNS <- list(
  m7    = list(spec = "types_dist",           family = "tob", seed = 2026),
  m8    = list(spec = "types_dist_comm",      family = "tob", seed = 2026),
  m9    = list(spec = "types_dist_comm_mhi",  family = "tob", seed = 2026),
  m10   = list(spec = "full_race",            family = "tob", seed = 2026),
  m5s2  = list(spec = "types",                family = "tob", seed = 2027),
  m5s3  = list(spec = "types",                family = "tob", seed = 2028),
  m5s4  = list(spec = "types",                family = "tob", seed = 2029),
  m6s2  = list(spec = "full",                 family = "tob", seed = 2027),
  m6s3  = list(spec = "full",                 family = "tob", seed = 2028),
  m6s4  = list(spec = "full",                 family = "tob", seed = 2029),
  m5rrl = list(spec = "types",                family = "rrl", seed = 2026),
  m6rrl = list(spec = "full",                 family = "rrl", seed = 2026)
)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- "summary"
bad <- setdiff(args, c(names(RUNS), "summary"))
if (length(bad)) stop("Unknown run(s): ", paste(bad, collapse = ", "), ". Runs: ", paste(names(RUNS), collapse = ", "),
                      ", summary", call. = FALSE)

for (p in c("amen", "coda")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the ", p, " package first: install.packages(c(\"amen\", \"coda\"))", call. = FALSE)
}
P <- path.expand(CONFIG$project)
Q <- path.expand(CONFIG$private)
# With AME_DIAG=1 the diagonal of Z is redrawn at every iteration (see the change to amen::ame below), and the fits
# and outputs go to diag/ under the private folder and under Analysis. The row-rank likelihood redraws the diagonal
# already, so its two fits are not repeated: the earlier ones are read.
DIAG <- Sys.getenv("AME_DIAG") == "1"
QR <- if (DIAG) file.path(dirname(Q), "diag", "ame") else Q
OUT <- if (DIAG) file.path(P, "Analysis", "diag", "ame", "rev12") else file.path(P, "Analysis", "ame", "rev12")
FITS <- file.path(QR, "rev12")
for (d in c(OUT, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(FITS))) stop("The fits must stay outside Dropbox.", call. = FALSE)
say <- function(...) message(sprintf(...))

# ---- the same local copy of amen::ame as ame_models.R (keeps the sender and receiver effects of every saved draw) -----
src <- deparse(amen::ame, width.cutoff = 500L)
pat <- "!is\\.na\\(Z\\)\\s*&&\\s*Z\\s*<\\s*0"
src <- gsub(pat, "!is.na(Z) & Z < 0", src)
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

# ---- data (as in ame_models.R) ----------------------------------------------------------------------------------------
raw <- read.csv(file.path(Q, "theta_397.csv"), check.names = FALSE, colClasses = "character")
ids <- raw[[1]]
n <- length(ids)
stopifnot(identical(colnames(raw)[-1], ids))
theta <- matrix(as.numeric(as.matrix(raw[, -1])), n, n, dimnames = list(ids, ids))
INP <- file.path(P, "Analysis", "ame", "inputs")
nod <- read.csv(file.path(INP, "nodal_covariates.csv"), colClasses = c(tract10 = "character", group = "character"))
nod <- nod[match(ids, nod$tract10), ]
stopifnot(identical(nod$tract10, ids))
dy <- read.csv(file.path(INP, "dyadic_covariates.csv.gz"), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij <- cbind(match(dy$home_tract10, ids), match(dy$dest_tract10, ids))
stopifnot(!anyNA(ij), nrow(ij) == n * (n - 1))
D <- matrix(0, n, n); D[ij] <- dy$dist_km
CM <- matrix(0, n, n); CM[ij] <- dy$commuters
off <- row(D) != col(D)
zs <- function(x) (x - mean(x)) / sd(x)
zd <- function(M) { v <- M[off]; Z <- (M - mean(v)) / sd(v); diag(Z) <- 0; Z }

# racial and ethnic dissimilarity of two tracts: half the sum of the absolute differences between their shares of
# non-Hispanic white, Black, and Asian residents, Hispanic residents, and all others
r3 <- read.csv(file.path(P, "Data", "acs", "B03002_acs5_2019_tracts_53033.csv"), colClasses = c(GEOID = "character"))
r3 <- r3[match(ids, r3$GEOID), ]
stopifnot(identical(r3$GEOID, ids))
tot <- r3$B03002_001E
G5 <- cbind(r3$B03002_003E, r3$B03002_004E, r3$B03002_006E, r3$B03002_012E)
G5 <- cbind(G5, tot - rowSums(G5)) / tot
RACE <- matrix(0, n, n)
for (g in seq_len(ncol(G5))) RACE <- RACE + abs(outer(G5[, g], G5[, g], "-"))
RACE <- RACE / 2

XC <- cbind(land = zs(log(nod$land_km2)), dens = zs(log(nod$density)), mhi = zs(log(nod$mhi)),
            transit = zs(log1p(nod$transit_freq)))
rownames(XC) <- ids
types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")
lab <- c(enclave = "E", mixed = "M", native = "N")[nod$group]
pairlab <- outer(lab, lab, function(a, b) paste0(a, "2", b))
XD <- array(0, c(n, n, 3 + length(types)), dimnames = list(ids, ids, c("dist", "comm", "race", types)))
XD[, , "dist"] <- zd(log(pmax(D, 0.1)))
XD[, , "comm"] <- zd(log1p(CM))
XD[, , "race"] <- zd(RACE)
for (t in types) { M <- (pairlab == t) * 1; diag(M) <- 0; XD[, , t] <- M }
SPECS <- list(
  types               = list(col = character(0),                        dyad = types),
  types_dist          = list(col = character(0),                        dyad = c("dist", types)),
  types_dist_comm     = list(col = character(0),                        dyad = c("dist", "comm", types)),
  types_dist_comm_mhi = list(col = "mhi",                               dyad = c("dist", "comm", types)),
  full                = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", types)),
  full_race           = list(col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", "race", types))
)
outcome <- function(family) {
  Y <- if (family == "tob") pmax(log(theta / CONFIG$floor), 0) else log(theta + CONFIG$floor)
  Y <- matrix(Y, n, n, dimnames = list(ids, ids))
  diag(Y) <- NA
  Y
}

# ---- fit -------------------------------------------------------------------------------------------------------------
fit_file <- function(run) file.path(if (DIAG && identical(RUNS[[run]]$family, "rrl")) file.path(Q, "rev12") else FITS,
                                    paste0(run, ".rds"))
for (run in setdiff(args, "summary")) {
  r <- RUNS[[run]]; s <- SPECS[[r$spec]]
  if (file.exists(fit_file(run))) { say("%s: already fitted, skipped (delete %s to refit)", run, fit_file(run)); next }
  a <- list(Y = outcome(r$family), family = r$family, R = 0, seed = r$seed, nscan = CONFIG$nscan, burn = CONFIG$burn,
            odens = CONFIG$odens, plot = FALSE, print = FALSE, Xdyad = XD[, , s$dyad, drop = FALSE])
  if (length(s$col)) a$Xcol <- XC[, s$col, drop = FALSE]
  if ("gof" %in% names(formals(AME))) a$gof <- FALSE
  say("%s (%s, %s, seed %d): started at %s", run, r$spec, r$family, r$seed, format(Sys.time(), "%H:%M"))
  t0 <- Sys.time()
  fit <- do.call(AME, a)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit$settings <- list(run = run, spec = r$spec, family = r$family, seed = r$seed, floor = CONFIG$floor,
                       nscan = CONFIG$nscan, burn = CONFIG$burn, odens = CONFIG$odens, minutes = el,
                       dyad = s$dyad, col = s$col)
  saveRDS(fit, fit_file(run))
  say("%s: done in %.1f minutes", run, el)
}
if (!("summary" %in% args)) quit(save = "no")

# ---- summaries ---------------------------------------------------------------------------------------------------------
# Draws of the identified quantities: the regression and variance parameters, the contrasts between each type of tract
# pair and native-to-native pairs (Eq 8 of the paper: coefficient plus the mean sender effect of the origin type and the
# mean receiver effect of the destination type, minus those of native tracts), and the log odds ratios psi, which
# depend on the coefficients only.
draws_of <- function(fit) {
  B <- fit$BETA
  colnames(B) <- sub("\\.(row|col|dyad|node)$", "", colnames(B))
  out <- cbind(B, fit$VC)
  bt <- function(t) if (t %in% colnames(B)) B[, t] else rep(0, nrow(B))
  out <- cbind(out,
               psi_EN = bt("E2E") - bt("E2N") - bt("N2E"),
               psi_MN = bt("M2M") - bt("M2N") - bt("N2M"),
               psi_EM = bt("E2E") + bt("M2M") - bt("E2M") - bt("M2E"))
  if (!is.null(fit$ADRAWS) && !is.null(fit$BDRAWS)) {
    am <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$ADRAWS[, lab == g, drop = FALSE]))
    bm <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$BDRAWS[, lab == g, drop = FALSE]))
    for (t in types) {
      u <- substr(t, 1, 1); v <- substr(t, 3, 3)
      out <- cbind(out, bt(t) + am[, u] + bm[, v] - am[, "N"] - bm[, "N"])
      colnames(out)[ncol(out)] <- paste0("delta_", t)
    }
  }
  out
}
first_chain <- function(k) file.path(QR, "fits", sprintf("model%d_tob.rds", k))
fits <- list()
for (run in names(RUNS)) if (file.exists(fit_file(run))) fits[[run]] <- readRDS(fit_file(run))
for (k in 5:6) if (file.exists(first_chain(k))) fits[[sprintf("m%ds1", k)]] <- readRDS(first_chain(k))
if (!length(fits)) stop("No fits found in ", FITS, call. = FALSE)

summ <- list()
for (run in names(fits)) {
  ch <- draws_of(fits[[run]])
  mc <- coda::mcmc(ch)
  q <- apply(ch, 2, quantile, probs = c(0.5, 0.025, 0.975))
  gz <- tryCatch(coda::geweke.diag(mc)$z, error = function(e) rep(NA_real_, ncol(ch)))
  st <- fits[[run]]$settings
  spec_name <- if (is.null(st$spec)) NA_character_ else if (is.list(st$spec)) as.character(st$spec$name) else as.character(st$spec)
  summ[[run]] <- data.frame(run = run, spec = spec_name,
                            family = if (is.null(st$family)) "tob" else st$family,
                            seed = if (is.null(st$seed)) CONFIG$seed else st$seed,
                            parameter = colnames(ch), median = q[1, ], lo = q[2, ], hi = q[3, ],
                            ess = as.numeric(coda::effectiveSize(mc)), geweke_z = as.numeric(gz), row.names = NULL)
}
S <- do.call(rbind, summ)
write.csv(S, file.path(OUT, "posterior_summaries_rev12.csv"), row.names = FALSE)

# Gelman-Rubin potential scale reduction factors over the four chains of models (5) and (6)
gr <- list()
for (k in 5:6) {
  runs <- c(sprintf("m%ds1", k), sprintf("m%ds%d", k, 2:4))
  runs <- runs[runs %in% names(fits)]
  if (length(runs) < 2) next
  chs <- lapply(runs, function(r) draws_of(fits[[r]]))
  common <- Reduce(intersect, lapply(chs, colnames))
  ml <- coda::mcmc.list(lapply(chs, function(x) coda::mcmc(x[, common, drop = FALSE])))
  g <- coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf
  gr[[k]] <- data.frame(model = k, chains = length(runs), parameter = rownames(g), rhat = g[, 1], rhat_upper = g[, 2],
                        row.names = NULL)
}
if (length(gr)) write.csv(do.call(rbind, gr), file.path(OUT, "gelman_rubin_rev12.csv"), row.names = FALSE)

info <- c(sprintf("Run finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
          sprintf("%s; amen %s; coda %s", R.version.string, as.character(utils::packageVersion("amen")),
                  as.character(utils::packageVersion("coda"))),
          sprintf("diagonal of Z redrawn at every iteration (AME_DIAG=1): %s", DIAG),
          sprintf("fits summarized: %s", paste(names(fits), collapse = ", ")),
          sprintf("minutes: %s", paste(sapply(names(fits), function(r) {
            m <- fits[[r]]$settings$minutes; sprintf("%s %s", r, if (is.null(m)) "NA" else sprintf("%.1f", m)) }),
            collapse = "; ")),
          if (length(gr)) sprintf("largest R-hat: %s", paste(sapply(gr[!sapply(gr, is.null)], function(d)
            sprintf("model %d %.3f", d$model[1], max(d$rhat, na.rm = TRUE))), collapse = "; ")) else "R-hat: fewer than two chains")
writeLines(info, file.path(OUT, "run_info_rev12.txt"))
say("%s", paste(info, collapse = "\n"))
say("Wrote %s", file.path(OUT, "posterior_summaries_rev12.csv"))
