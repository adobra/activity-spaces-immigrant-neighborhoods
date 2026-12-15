# ame_models.R
# Refits the six AME network regressions of Table 3 on the rebuilt activity-space matrix, then writes
# posterior summaries and the convergence diagnostics for S1 Appendix.
#
# Run it from RStudio:
#   setwd("<project folder>"); source("<repository>/code/ame_models.R")
# or set the environment variables PROJECT_DIR and SAFEGRAPH_DIR (see the README).
# It needs the amen and coda packages:  install.packages(c("amen", "coda"))
# Each model can take from several minutes to an hour, depending on the computer. Every model is saved as soon as it
# finishes, and a re-run skips models already fitted (delete a model's .rds file to refit it), so re-running the
# script after all six are saved only rebuilds the summaries below, in under a minute.
# With AME_DIAG=1 in the environment, as in
#   AME_DIAG=1 Rscript code/ame_models.R ...
# the fits redraw the diagonal of the latent matrix at every iteration (see the change to amen::ame below), and the
# fits and outputs go to diag/ under the private folder and under Analysis, so the earlier ones are kept.
# code/run_diag_refits.sh runs every such fit.
#
# Inputs (written by ame_inputs.py)
#   ~/safegraph2_data/derived/ame/theta_397.csv           outcome matrix (SafeGraph-derived, kept outside Dropbox)
#   Analysis/ame/inputs/nodal_covariates.csv               tract covariates (public data)
#   Analysis/ame/inputs/dyadic_covariates.csv.gz           distance and LODES commuters for every ordered tract pair
# Outputs
#   ~/safegraph2_data/derived/ame/fits/model<k>_<family>.rds   full fits (they hold fitted tract-pair values, so they
#                                                              stay outside Dropbox)
#   ~/safegraph2_data/derived/ame/tract_effects.csv            posterior mean sender and receiver effect of each tract
#   Analysis/ame/posterior_draws.csv.gz            saved draws of the regression and variance parameters (long format)
#   Analysis/ame/posterior_summaries.csv           every parameter of every model: median, 95% interval, mean, sd,
#                                                  effective sample size, Geweke z
#   Analysis/ame/figures/S1_trace_model<k>.pdf     trace plots for S1 Appendix
#   Analysis/ame/run_info.txt                      settings, package versions, run times
#
# Model (Hoff's social relations regression model, amen::ame with R = 0)
#   Outcome: y_jk = log(theta_jk / floor) for tract pairs with theta_jk >= floor; pairs below the floor (including
#   pairs with no observed time) are censored at zero in a tobit AME model (family "tob"). With family = "nrm" the
#   outcome is log(theta_jk + floor) in a normal AME model instead.
#   Destination-tract covariates (Xcol): land area, population density, median household income, transit service.
#   Dyadic covariates (Xdyad): distance, LODES commuters, and the eight origin-to-destination tract-type indicators
#   (reference: native to native, N2N).
#   Continuous covariates are logged (log1p for commuters and transit service) and standardized, so their
#   coefficients are per standard deviation.

CONFIG <- list(
  project = Sys.getenv("PROJECT_DIR", getwd()),                                        # Data/, Analysis/
  private = file.path(Sys.getenv("SAFEGRAPH_DIR", "~/safegraph2_data"), "derived", "ame"),  # theta_397.csv, fits
  family  = "tob",     # "tob" (tobit, censored below the floor) or "nrm" (normal, log(theta + floor))
  floor   = 1e-6,      # about one short visit by one sampled device
  nscan   = 10000,     # iterations after burn-in
  burn    = 1000,
  odens   = 10,        # keep every 10th iteration: 1,000 saved draws per parameter
  seed    = 2026,
  models  = 1:6
)
# From a terminal, `Rscript code/ame_models.R 3 4` fits only the models named, so that several models can be fitted at
# once in separate terminals or background jobs; such a run stops after fitting. A run without model numbers (or from
# RStudio) skips the models already saved and builds the summaries below.
cli <- suppressWarnings(as.integer(commandArgs(trailingOnly = TRUE)))
FIT_ONLY <- length(cli) > 0 && !anyNA(cli) && all(cli %in% 1:6)
if (FIT_ONLY) CONFIG$models <- cli

# ---- setup ------------------------------------------------------------------------------------------------------
for (p in c("amen", "coda")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Install the ", p, " package first: install.packages(c(\"amen\", \"coda\"))", call. = FALSE)
  }
}
P <- path.expand(CONFIG$project)
Q <- path.expand(CONFIG$private)
OUT <- file.path(P, "Analysis", "ame")                                  # inputs in OUT/inputs
DIAG <- Sys.getenv("AME_DIAG") == "1"                                   # change 3 to amen::ame below
RES <- if (DIAG) file.path(P, "Analysis", "diag", "ame") else OUT       # summaries and figures
QR <- if (DIAG) file.path(dirname(Q), "diag", "ame") else Q             # fits and tract effects
FIG <- file.path(RES, "figures")
FITS <- file.path(QR, "fits")
for (d in c(RES, FIG, FITS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (grepl("dropbox", tolower(QR))) stop("CONFIG$private is inside Dropbox; SafeGraph-derived files must stay outside it.")
say <- function(...) message(sprintf(...))

# Two changes to a local copy of amen::ame, and a third with AME_DIAG=1. The first two change nothing else in the
# sampler and add no random numbers, so a fit with the same seed gives the same draws as before.
#  1. amen 1.4.x sets the tobit starting values with `!is.na(Z) && Z<0`, an `&&` on a whole matrix, which R 4.3 and
#     later reject ("'length = ...' in coercion to 'logical(1)'"); that `&&` becomes `&` (for non-negative Y the
#     corrected line selects no entries, as intended).
#  2. The sender and receiver effects (a, b) of every saved iteration are kept (fit$ADRAWS, fit$BDRAWS). The type of a
#     tract pair is fixed by the types of its two tracts, so the coefficients of the tract-pair types trade off against
#     the group means of a and b, and only their sums are identified; the contrasts between types reported in the
#     paper add these group means draw by draw (ame_from_rds.py).
src <- deparse(amen::ame, width.cutoff = 500L)
pat <- "!is\\.na\\(Z\\)\\s*&&\\s*Z\\s*<\\s*0"
PATCHED <- any(grepl(pat, src))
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
#  3. With AME_DIAG=1 only: the tobit sampler treats the diagonal of Z as missing data. A tract paired with itself has no
#     outcome, and amen's tobit update (rZ_tob_fc) never changes the diagonal of Z, which keeps its starting value (the
#     mean outcome plus the row and column means of the tract) for the whole run and acts as fixed data. After every
#     tobit update the diagonal is drawn from its model distribution, normal with mean diag(EZ) and variance
#     s2 (1 + rho), as amen does for its normal family (code/review5/review5_diag_refit.R tests this change).
if (DIAG) src <- patch_line(src, "^\\s*Z\\s*<-\\s*rZ_tob_fc\\(",
                            after = "; diag(Z) <- rnorm(nrow(Z), diag(EZ), sqrt(s2 * (1 + rho)))")
AME <- eval(parse(text = src), envir = asNamespace("amen"))
say("Using a copy of amen::ame that keeps the sender and receiver effects of each saved iteration%s%s.",
    if (PATCHED) ", with the tobit starting-value line fixed for R >= 4.3 (&& -> &)" else "",
    if (DIAG) ", with the diagonal of Z redrawn at every iteration (fits and outputs in diag/)" else "")

# ---- data -------------------------------------------------------------------------------------------------------
raw <- read.csv(file.path(Q, "theta_397.csv"), check.names = FALSE, colClasses = "character")
ids <- raw[[1]]
n <- length(ids)
stopifnot(identical(colnames(raw)[-1], ids))
theta <- matrix(as.numeric(as.matrix(raw[, -1])), n, n, dimnames = list(ids, ids))

nod <- read.csv(file.path(OUT, "inputs", "nodal_covariates.csv"), colClasses = c(tract10 = "character", group = "character"))
nod <- nod[match(ids, nod$tract10), ]
stopifnot(identical(nod$tract10, ids))
dy <- read.csv(file.path(OUT, "inputs", "dyadic_covariates.csv.gz"),
               colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
ij <- cbind(match(dy$home_tract10, ids), match(dy$dest_tract10, ids))
stopifnot(!anyNA(ij), nrow(ij) == n * (n - 1))
D <- matrix(0, n, n); D[ij] <- dy$dist_km
CM <- matrix(0, n, n); CM[ij] <- dy$commuters

off <- row(D) != col(D)
zs <- function(x) (x - mean(x)) / sd(x)                              # nodal: standardize over the 397 tracts
zd <- function(M) { v <- M[off]; Z <- (M - mean(v)) / sd(v); diag(Z) <- 0; Z }   # dyadic: over the ordered pairs

if (CONFIG$family == "tob") {
  Y <- pmax(log(theta / CONFIG$floor), 0)
} else {
  Y <- log(theta + CONFIG$floor)
}
Y <- matrix(Y, n, n, dimnames = list(ids, ids))
diag(Y) <- NA

XC <- cbind(land = zs(log(nod$land_km2)), dens = zs(log(nod$density)), mhi = zs(log(nod$mhi)),
            transit = zs(log1p(nod$transit_freq)))
rownames(XC) <- ids
types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")
lab <- c(enclave = "E", mixed = "M", native = "N")[nod$group]
pairlab <- outer(lab, lab, function(a, b) paste0(a, "2", b))
XD <- array(0, c(n, n, 2 + length(types)), dimnames = list(ids, ids, c("dist", "comm", types)))
XD[, , "dist"] <- zd(log(pmax(D, 0.1)))
XD[, , "comm"] <- zd(log1p(CM))
for (t in types) { M <- (pairlab == t) * 1; diag(M) <- 0; XD[, , t] <- M }

SPECS <- list(
  list(name = "(1) Physical",     col = c("land", "dens"),                   dyad = "dist"),
  list(name = "(2) Economic",     col = "mhi",                               dyad = "comm"),
  list(name = "(3) Social",       col = "transit",                           dyad = character(0)),
  list(name = "(4) Control",      col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm")),
  list(name = "(5) Enclave",      col = character(0),                        dyad = types),
  list(name = "(6) Neighborhood", col = c("land", "dens", "mhi", "transit"), dyad = c("dist", "comm", types))
)
pairs_obs <- sum(!is.na(Y))
pairs_cens <- if (CONFIG$family == "tob") sum(Y == 0, na.rm = TRUE) else 0
say("Data: %d tracts, %d ordered tract pairs, %d of them below the floor (%.1f%%)",
    n, pairs_obs, sum(theta[off] < CONFIG$floor), 100 * mean(theta[off] < CONFIG$floor))

# ---- fit --------------------------------------------------------------------------------------------------------
fit_file <- function(k) file.path(FITS, sprintf("model%d_%s.rds", k, CONFIG$family))
times <- c()
for (k in CONFIG$models) {
  s <- SPECS[[k]]
  if (file.exists(fit_file(k))) {
    if (any(s$dyad %in% types) && is.null(readRDS(fit_file(k))$ADRAWS)) {
      # fits of models with tract-pair types need the draws of the sender and receiver effects: refit (same seed, so the
      # other draws are unchanged); the earlier fit is kept as model<k>_<family>_noab.rds
      file.rename(fit_file(k), sub("\\.rds$", "_noab.rds", fit_file(k)))
      say("Model %s: the saved fit has no draws of the sender and receiver effects, so it is fitted again", s$name)
    } else {
      say("Model %s: already fitted, skipped", s$name); next
    }
  }
  args <- list(Y = Y, family = CONFIG$family, R = 0, seed = CONFIG$seed, nscan = CONFIG$nscan,
               burn = CONFIG$burn, odens = CONFIG$odens, plot = FALSE, print = FALSE)
  if (length(s$dyad)) args$Xdyad <- XD[, , s$dyad, drop = FALSE]
  if (length(s$col)) args$Xcol <- XC[, s$col, drop = FALSE]
  if ("gof" %in% names(formals(AME))) args$gof <- FALSE
  say("Model %s: started at %s", s$name, format(Sys.time(), "%H:%M"))
  t0 <- Sys.time()
  fit <- do.call(AME, args)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  times[s$name] <- el
  fit$settings <- c(CONFIG[c("family", "floor", "nscan", "burn", "odens", "seed")], list(spec = s, minutes = el))
  saveRDS(fit, fit_file(k))
  say("Model %s: done in %.1f minutes", s$name, el)
}
if (FIT_ONLY) {
  say("Fitted model(s) %s. When all six are saved, run the script without model numbers for the summaries.",
      paste(cli, collapse = ", "))
  if (!interactive()) quit(save = "no")
}

# ---- summaries and diagnostics -----------------------------------------------------------------------------------
key_of <- function(nm) sub("\\.(row|col|dyad|node)$", "", nm)
summ <- list(); draws <- list(); eff <- list(); mins <- c(); rfit <- c()
by_id <- function(v) if (is.null(names(v))) as.numeric(v) else as.numeric(v[ids])
for (k in seq_along(SPECS)) {
  if (!file.exists(fit_file(k))) next
  fit <- readRDS(fit_file(k))
  ch <- cbind(fit$BETA, fit$VC)
  # amen names a lone dyadic covariate ".dyad": give it its name from the model specification
  if (length(SPECS[[k]]$dyad) == 1) colnames(ch)[colnames(ch) == ".dyad"] <- paste0(SPECS[[k]]$dyad, ".dyad")
  nm <- SPECS[[k]]$name
  # saved draws of the regression and variance parameters (no tract-level data), for differences between parameters
  draws[[k]] <- data.frame(model = k, draw = rep(seq_len(nrow(ch)), ncol(ch)),
                           parameter = rep(colnames(ch), each = nrow(ch)), value = as.vector(ch))
  # posterior means of each tract's sender (row) and receiver (column) effects
  eff[[k]] <- data.frame(model = k, tract10 = ids, row_effect = by_id(fit$APM), col_effect = by_id(fit$BPM))
  if (!is.null(fit$ADRAWS)) {
    gm <- sapply(c("E", "M", "N"), function(g) cbind(rowMeans(fit$ADRAWS[, lab == g, drop = FALSE]),
                                                   rowMeans(fit$BDRAWS[, lab == g, drop = FALSE])), simplify = FALSE)
    G <- do.call(cbind, gm); colnames(G) <- paste0(rep(c("abar_", "bbar_"), 3), rep(c("E", "M", "N"), each = 2))
    draws[[k]] <- rbind(draws[[k]], data.frame(model = k, draw = rep(seq_len(nrow(G)), ncol(G)),
                                               parameter = rep(colnames(G), each = nrow(G)), value = as.vector(G)))
  }
  mins[nm] <- if (is.null(fit$settings$minutes)) NA_real_ else fit$settings$minutes
  if (!is.null(fit$YPM)) {
    yp <- matrix(as.numeric(fit$YPM), n, n); ok <- off & is.finite(yp)
    rfit[nm] <- cor(yp[ok], Y[ok])
  }
  mc <- coda::mcmc(ch)
  q <- apply(ch, 2, quantile, probs = c(0.5, 0.025, 0.975))
  gz <- tryCatch(coda::geweke.diag(mc)$z, error = function(e) rep(NA_real_, ncol(ch)))
  summ[[k]] <- data.frame(model = k, model_name = SPECS[[k]]$name, parameter = colnames(ch),
                          key = key_of(colnames(ch)), median = q[1, ], lo = q[2, ], hi = q[3, ],
                          mean = colMeans(ch), sd = apply(ch, 2, sd),
                          ess = as.numeric(coda::effectiveSize(mc)), geweke_z = as.numeric(gz), row.names = NULL)
  pdf(file.path(FIG, sprintf("S1_trace_model%d.pdf", k)), width = 7.5, height = 9.5)
  op <- par(mfrow = c(6, 3), mar = c(3, 3, 2, 0.5), mgp = c(1.7, 0.5, 0), cex = 0.6, oma = c(0, 0, 2, 0))
  for (j in seq_len(ncol(ch))) {
    plot(ch[, j], type = "l", lwd = 0.4, col = "grey25", xlab = "Saved draw", ylab = "", main = colnames(ch)[j])
    abline(h = median(ch[, j]), col = "#257de0", lwd = 1)
    if (j %% 18 == 1) mtext(sprintf("Model %s: trace plots after burn-in", SPECS[[k]]$name), outer = TRUE, cex = 0.8)
  }
  par(op)
  dev.off()
}
S <- do.call(rbind, summ)
write.csv(S, file.path(RES, "posterior_summaries.csv"), row.names = FALSE)
con <- gzfile(file.path(RES, "posterior_draws.csv.gz"), "w")
write.csv(do.call(rbind, draws), con, row.names = FALSE)
close(con)
write.csv(do.call(rbind, eff), file.path(QR, "tract_effects.csv"), row.names = FALSE)   # tract-level, kept with the fits

# ---- Table 2 ---------------------------------------------------------------------------------------------------
# The manuscript's table and coefficient figure come from ame_from_rds.py and ame_report.py, which report the
# identified contrasts between types of tract pairs (see the note on fit$ADRAWS above).

# ---- run information ---------------------------------------------------------------------------------------------
info <- c(sprintf("Run finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
          sprintf("%s; amen %s; coda %s", R.version.string, as.character(utils::packageVersion("amen")),
                  as.character(utils::packageVersion("coda"))),
          sprintf("family = %s, floor = %g, nscan = %d, burn = %d, odens = %d, seed = %d", CONFIG$family, CONFIG$floor,
                  CONFIG$nscan, CONFIG$burn, CONFIG$odens, CONFIG$seed),
          sprintf("amen::ame tobit starting-value fix (&& -> &) applied: %s", PATCHED),
          sprintf("diagonal of Z redrawn at every iteration (AME_DIAG=1): %s", DIAG),
          sprintf("tracts = %d, tract pairs = %d, censored pairs = %d", n, pairs_obs, pairs_cens),
          sprintf("minutes per model: %s", paste(sprintf("%s %.1f", names(mins), mins), collapse = "; ")),
          sprintf("correlation of observed and posterior mean fitted values: %s",
                  paste(sprintf("%s %.3f", names(rfit), rfit), collapse = "; ")),
          sprintf("lowest effective sample size: %.0f; largest |Geweke z|: %.2f",
                  min(S$ess, na.rm = TRUE), max(abs(S$geweke_z), na.rm = TRUE)))
writeLines(info, file.path(RES, "run_info.txt"))
say("%s", paste(info, collapse = "\n"))
say("Done. Next: python3 code/ame_from_rds.py %s %s", FITS, if (DIAG) "Analysis/diag/ame" else "Analysis/ame")
