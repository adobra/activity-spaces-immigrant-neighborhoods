# review5_network_more.R
# More network regressions for revision 34, with the same local copy of amen::ame as review5_network.R:
#   s7_2, s7_3, s7_4   three more chains of the unadjusted model with distance added (m7 of revision 12). Its single
#                      chain drifts: Geweke |z| > 2 for nine of its 19 identified quantities (S1 Appendix, Table D).
#   s8_2, s8_3, s8_4   three more chains of the unadjusted model with distance and commuting added (m8)
#   s9_2, s9_3, s9_4   three more chains of the unadjusted model with distance, commuting, and income added (m9)
#   pc_6, pc_r         the adjusted and race-adjusted models with the distance between centers of population and the
#                      Lake Washington and Vashon ferry indicators in place of the straight-line distance (as the gravity
#                      models of S2 Table R)
#
# Run from a terminal, in the repository folder. Fits that exist are skipped, so the command can be repeated after an
# interruption. Each fit takes about 30 to 60 minutes. Memory: about 0.3 GB per worker.
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript code/review5/review5_network_more.R fit all 8
#   Rscript code/review5/review5_network_more.R summary
# Other forms:  ... fit s7_2 s7_3 s7_4 3   |   ... list
# With AME_DIAG=1 in the environment, as in
#   AME_DIAG=1 Rscript code/review5/review5_network_more.R ...
# the fits redraw the diagonal of the latent matrix at every iteration (see the change to amen::ame below), and the
# fits and outputs go to diag/ under the private folder and under Analysis, so the earlier ones are kept.
# code/run_diag_refits.sh runs every such fit.
# Needs the amen and coda packages (installed for review5_network.R).
#
# Inputs
#   ~/safegraph2_data/derived/ame/theta_397.csv                 relational strengths
#   ~/safegraph2_data/derived/ame/rev12/m7.rds, m8.rds, m9.rds  first chains (ame_models_rev12.R)
#   Analysis/ame/inputs/nodal_covariates.csv, Analysis/ame/inputs/dyadic_covariates.csv.gz
#   Analysis/sensitivity/review5/inputs/dyads_review5.csv.gz                population-center distances, lake, ferry
#   Data/acs/B03002_acs5_2019_tracts_53033.csv                              race by Hispanic origin
# Outputs
#   ~/safegraph2_data/derived/review5/fits_more/<run>.rds       fits (outside Dropbox)
#   Analysis/sensitivity/review5/network_more_summary.csv   posterior mean, 95% credible interval, number of samples
#                                                           above zero, ESS and Geweke z of every identified quantity,
#                                                           by run (the last 900 of the 1,000 saved samples)
#   Analysis/sensitivity/review5/network_more_rhat.csv      R-hat over the four chains of m7, m8, and m9, with the
#                                                           posterior means and 95% credible intervals of the pooled chains

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R5_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor   = 1e-6,
  nscan   = 10000,
  burn    = 1000,
  odens   = 10,
  drop    = 100              # saved samples discarded as burn-in in the summaries, as in the paper
)
types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")

# ---- runs --------------------------------------------------------------------------------------------------------------
RUNS <- list()
for (k in 2:4) {
  RUNS[[sprintf("s7_%d", k)]] <- list(spec = "types_dist", seed = 2025 + k)
  RUNS[[sprintf("s8_%d", k)]] <- list(spec = "types_dist_comm", seed = 2025 + k)
  RUNS[[sprintf("s9_%d", k)]] <- list(spec = "types_dist_comm_mhi", seed = 2025 + k)
}
RUNS[["pc_6"]] <- list(spec = "full_pclf", seed = 2026)
RUNS[["pc_r"]] <- list(spec = "full_race_pclf", seed = 2026)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- "list"
mode <- args[1]
if (mode == "list") {
  cat(sprintf("%-6s %-22s seed %d\n", names(RUNS), sapply(RUNS, `[[`, "spec"), sapply(RUNS, `[[`, "seed")), sep = "")
  quit(save = "no")
}
if (!mode %in% c("fit", "summary")) stop("Use: fit <runs|all> <workers>, summary, or list", call. = FALSE)
for (p in c("amen", "coda", "parallel")) {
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
FITS <- file.path(QR, "review5", "fits_more")
for (d in c(OUT, RES, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(FITS))) stop("The fits must stay outside Dropbox.", call. = FALSE)
say <- function(...) message(sprintf(...))

# ---- the local copy of amen::ame used for the paper (as in review5_network.R) --------------------------------------------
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

# ---- data (as in ame_models_rev12.R and review5_network.R) ---------------------------------------------------------------
raw <- read.csv(file.path(Q, "ame", "theta_397.csv"), check.names = FALSE, colClasses = "character")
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
DKM <- matrix(0, n, n); DKM[ij] <- dy$dist_km
CM <- matrix(0, n, n); CM[ij] <- dy$commuters
dy5 <- read.csv(file.path(OUT, "inputs", "dyads_review5.csv.gz"),
                colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij5 <- cbind(match(dy5$home_tract10, ids), match(dy5$dest_tract10, ids))
stopifnot(!anyNA(ij5), nrow(ij5) == n * (n - 1))
DPC <- matrix(0, n, n); DPC[ij5] <- dy5$dist_pc_km
LAKE <- matrix(0, n, n); LAKE[ij5] <- dy5$lake
FERRY <- matrix(0, n, n); FERRY[ij5] <- dy5$ferry
off <- row(DKM) != col(DKM)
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
            transit = zs(log1p(nod$transit_freq)))
rownames(XC) <- ids
pairlab <- outer(lab, lab, function(a, b) paste0(a, "2", b))
dn <- c("dist", "distpc", "lake", "ferry", "comm", "race", types)
XD <- array(0, c(n, n, length(dn)), dimnames = list(ids, ids, dn))
XD[, , "dist"] <- zd(log(pmax(DKM, 0.1)))
XD[, , "distpc"] <- zd(log(pmax(DPC, 0.1)))
XD[, , "lake"] <- LAKE
XD[, , "ferry"] <- FERRY
XD[, , "comm"] <- zd(log1p(CM))
XD[, , "race"] <- zd(RACE)
for (t in types) { M <- (pairlab == t) * 1; diag(M) <- 0; XD[, , t] <- M }
SPECS <- list(
  types_dist          = list(col = character(0), dyad = c("dist", types)),
  types_dist_comm     = list(col = character(0), dyad = c("dist", "comm", types)),
  types_dist_comm_mhi = list(col = "mhi", dyad = c("dist", "comm", types)),
  full_pclf           = list(col = c("land", "dens", "mhi", "transit"), dyad = c("distpc", "lake", "ferry", "comm", types)),
  full_race_pclf      = list(col = c("land", "dens", "mhi", "transit"),
                             dyad = c("distpc", "lake", "ferry", "comm", "race", types))
)
Y <- pmax(log(theta / CONFIG$floor), 0)
Y <- matrix(Y, n, n, dimnames = list(ids, ids))
diag(Y) <- NA

# ---- fit ---------------------------------------------------------------------------------------------------------------
fit_file <- function(run) file.path(FITS, paste0(run, ".rds"))
fit_one <- function(run) {
  r <- RUNS[[run]]
  s <- SPECS[[r$spec]]
  if (file.exists(fit_file(run))) return(sprintf("%s: exists", run))
  a <- list(Y = Y, family = "tob", R = 0, seed = r$seed, nscan = CONFIG$nscan, burn = CONFIG$burn, odens = CONFIG$odens,
            plot = FALSE, print = FALSE, Xdyad = XD[, , s$dyad, drop = FALSE])
  if (length(s$col)) a$Xcol <- XC[, s$col, drop = FALSE]
  if ("gof" %in% names(formals(AME))) a$gof <- FALSE
  t0 <- Sys.time()
  fit <- tryCatch(do.call(AME, a), error = function(e) e)
  if (inherits(fit, "error")) return(sprintf("%s: FAILED: %s", run, conditionMessage(fit)))
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fit$settings <- list(run = run, spec = r$spec, seed = r$seed, floor = CONFIG$floor, nscan = CONFIG$nscan,
                       burn = CONFIG$burn, odens = CONFIG$odens, minutes = el, dyad = s$dyad, col = s$col)
  saveRDS(fit, fit_file(run))
  sprintf("%s: done in %.1f minutes", run, el)
}

if (mode == "fit") {
  sel <- args[-1]
  workers <- 1L
  if (length(sel) && grepl("^[0-9]+$", sel[length(sel)])) {
    workers <- as.integer(sel[length(sel)])
    sel <- sel[-length(sel)]
  }
  if (!length(sel) || "all" %in% sel) sel <- names(RUNS)
  bad <- setdiff(sel, names(RUNS))
  if (length(bad)) stop("Unknown run(s): ", paste(bad, collapse = ", "), call. = FALSE)
  todo <- sel[!file.exists(vapply(sel, fit_file, ""))]
  say("%d runs requested, %d to fit, %d workers, started %s", length(sel), length(todo), workers, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(todo, function(r) { m <- fit_one(r); message(m); m }, mc.cores = workers,
                            mc.preschedule = FALSE)
  say("%s", paste(unlist(res), collapse = "\n"))
  quit(save = "no")
}

# ---- summaries ---------------------------------------------------------------------------------------------------------
# Draws of the identified quantities: regression and variance parameters, the contrasts with native-to-native pairs
# (Eq 6 of the paper), the log odds ratios (Eq 7), the cyclic asymmetry, and the native-to-enclave minus
# enclave-to-native contrast. The first 100 saved samples of each chain are discarded, as in the paper.
draws_of <- function(fit) {
  B <- fit$BETA
  colnames(B) <- sub("\\.(row|col|dyad|node)$", "", colnames(B))
  out <- cbind(B, fit$VC)
  bt <- function(t) if (t %in% colnames(B)) B[, t] else rep(0, nrow(B))
  out <- cbind(out,
               psi_EN = bt("E2E") - bt("E2N") - bt("N2E"),
               psi_MN = bt("M2M") - bt("M2N") - bt("N2M"),
               psi_EM = bt("E2E") + bt("M2M") - bt("E2M") - bt("M2E"),
               cyclic = ((bt("E2M") - bt("M2E")) + (bt("M2N") - bt("N2M")) + (bt("N2E") - bt("E2N"))) / 6)
  if (!is.null(fit$ADRAWS) && !is.null(fit$BDRAWS)) {
    am <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$ADRAWS[, lab == g, drop = FALSE]))
    bm <- sapply(c("E", "M", "N"), function(g) rowMeans(fit$BDRAWS[, lab == g, drop = FALSE]))
    for (t in types) {
      u <- substr(t, 1, 1); v <- substr(t, 3, 3)
      out <- cbind(out, bt(t) + am[, u] + bm[, v] - am[, "N"] - bm[, "N"])
      colnames(out)[ncol(out)] <- paste0("delta_", t)
    }
    out <- cbind(out, n2e_minus_e2n = out[, "delta_N2E"] - out[, "delta_E2N"])
  }
  out[-seq_len(CONFIG$drop), , drop = FALSE]
}

first_chain <- function(r) file.path(QR, "ame", "rev12", paste0(r, ".rds"))
fits <- list()
for (run in names(RUNS)) if (file.exists(fit_file(run))) fits[[run]] <- readRDS(fit_file(run))
for (r in c("m7", "m8", "m9")) if (file.exists(first_chain(r))) fits[[r]] <- readRDS(first_chain(r))
if (!length(fits)) stop("No fits found in ", FITS, call. = FALSE)
DR <- lapply(fits, draws_of)

rows <- list()
for (run in names(DR)) {
  ch <- DR[[run]]
  mc <- coda::mcmc(ch)
  gz <- tryCatch(coda::geweke.diag(mc)$z, error = function(e) rep(NA_real_, ncol(ch)))
  rows[[run]] <- data.frame(run = run, parameter = colnames(ch), mean = colMeans(ch),
                            lo = apply(ch, 2, quantile, probs = 0.025), hi = apply(ch, 2, quantile, probs = 0.975),
                            n_pos = colSums(ch > 0), n = nrow(ch),
                            ess = as.numeric(coda::effectiveSize(mc)), geweke_z = as.numeric(gz), row.names = NULL)
}
S <- do.call(rbind, rows)
write.csv(S, file.path(RES, "network_more_summary.csv"), row.names = FALSE)

# R-hat over the four chains of the models with controls added one group at a time, and the pooled chains
rh <- list()
for (k in 7:9) {
  runs <- c(sprintf("m%d", k), sprintf("s%d_%d", k, 2:4))
  runs <- runs[runs %in% names(DR)]
  if (length(runs) < 2) next
  common <- Reduce(intersect, lapply(DR[runs], colnames))
  common <- setdiff(common, c(types, "intercept"))          # identified quantities only
  ml <- coda::mcmc.list(lapply(DR[runs], function(x) coda::mcmc(x[, common, drop = FALSE])))
  g <- coda::gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf
  pooled <- do.call(rbind, lapply(DR[runs], function(x) x[, common, drop = FALSE]))
  rh[[length(rh) + 1]] <- data.frame(model = sprintf("m%d", k), chains = length(runs), parameter = rownames(g),
                                     rhat = g[, 1], rhat_upper = g[, 2],
                                     pooled_mean = colMeans(pooled)[rownames(g)],
                                     pooled_lo = apply(pooled, 2, quantile, probs = 0.025)[rownames(g)],
                                     pooled_hi = apply(pooled, 2, quantile, probs = 0.975)[rownames(g)],
                                     row.names = NULL)
}
if (length(rh)) write.csv(do.call(rbind, rh), file.path(RES, "network_more_rhat.csv"), row.names = FALSE)

key <- S[S$parameter %in% c("psi_EN", "dist", "distpc", "lake", "ferry", "race"), ]
for (i in seq_len(nrow(key))) {
  say("%-6s %-7s mean %6.3f  95%% CI [%6.3f, %6.3f]  ESS %4.0f  Geweke %5.2f", key$run[i], key$parameter[i], key$mean[i],
      key$lo[i], key$hi[i], key$ess[i], key$geweke_z[i])
}
for (d in rh) say("%s: %d chains, largest R-hat %.3f (%s); pooled psi_EN %.3f [%.3f, %.3f]", d$model[1], d$chains[1],
                  max(d$rhat), d$parameter[which.max(d$rhat)], d$pooled_mean[d$parameter == "psi_EN"],
                  d$pooled_lo[d$parameter == "psi_EN"], d$pooled_hi[d$parameter == "psi_EN"])
say("Wrote %s", file.path(RES, "network_more_summary.csv"))
