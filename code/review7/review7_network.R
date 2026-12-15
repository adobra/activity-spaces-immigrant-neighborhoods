# review7_network.R  (review 7, F2)
# The race-adjusted network regression with the row-rank likelihood (S1 Table E has the unadjusted and adjusted models
# only). The censoring floor matters most in the race-adjusted model (S1 Table F), so this fit checks the race adjustment
# without a floor. Same data, covariates, priors, and sampler settings as the race-adjusted model (m10 of
# code/ame_models_rev12.R), with amen's row-rank likelihood (family "rrl"), which uses only the order of the relational
# strengths within each origin tract. The row-rank sampler draws the diagonal of the latent matrix itself, so the change
# to amen::ame that AME_DIAG=1 makes for the tobit fits is not needed.
#
# Run from a terminal (one fit, about 30 to 60 minutes):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_network.R fit
#   Rscript code/review7/review7_network.R summary
# Inputs: ~/safegraph2_data/derived/ame/theta_397.csv; Analysis/ame/inputs/; Data/acs/B03002_*.csv;
#         the adjusted row-rank fit ~/safegraph2_data/derived/ame/rev12/m6rrl.rds (for the comparison)
# Outputs: ~/safegraph2_data/derived/review7/fits/m10rrl.rds (outside Dropbox)
#          Analysis/sensitivity/review7/network_rrl_summary.csv

CONFIG <- list(
  project = Sys.getenv("R7_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R7_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  floor = 1e-6, nscan = 10000, burn = 1000, odens = 10, seed = 2026, drop = 100)
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "summary"
for (p in c("amen", "coda")) if (!requireNamespace(p, quietly = TRUE))
  stop("Install the ", p, " package first: install.packages(\"", p, "\")", call. = FALSE)
P <- CONFIG$project; Q <- CONFIG$private
FITS <- file.path(Q, "review7", "fits")
OUT <- file.path(P, "Analysis", "sensitivity", "review7")
for (d in c(FITS, OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

# ---- the local copy of amen::ame used for the paper (keeps the sender and receiver effects of every saved draw) -------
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
AME <- eval(parse(text = src), envir = asNamespace("amen"))

# ---- data (as in code/ame_models_rev12.R) --------------------------------------------------------------------------------
raw <- read.csv(file.path(Q, "ame", "theta_397.csv"), check.names = FALSE, colClasses = "character")
ids <- raw[[1]]; n <- length(ids)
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
Y <- log(theta + CONFIG$floor)                  # the row-rank likelihood uses only the order within each row
Y <- matrix(Y, n, n, dimnames = list(ids, ids)); diag(Y) <- NA

fit_file <- file.path(FITS, "m10rrl.rds")
if (mode == "fit") {
  if (file.exists(fit_file)) { say("m10rrl: already fitted (delete %s to refit)", fit_file); quit(save = "no") }
  a <- list(Y = Y, family = "rrl", R = 0, seed = CONFIG$seed, nscan = CONFIG$nscan, burn = CONFIG$burn, odens = CONFIG$odens,
            plot = FALSE, print = FALSE, Xdyad = XD[, , c("dist", "comm", "race", types), drop = FALSE], Xcol = XC)
  if ("gof" %in% names(formals(AME))) a$gof <- FALSE
  say("m10rrl: started %s", format(Sys.time(), "%H:%M"))
  t0 <- Sys.time()
  fit <- do.call(AME, a)
  fit$settings <- list(run = "m10rrl", spec = "full_race", family = "rrl", seed = CONFIG$seed,
                       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  saveRDS(fit, fit_file)
  say("m10rrl: done in %.1f minutes", fit$settings$minutes)
  quit(save = "no")
}

# ---- summary --------------------------------------------------------------------------------------------------------------
draws_of <- function(fit) {
  B <- fit$BETA
  colnames(B) <- sub("\\.(row|col|dyad|node)$", "", colnames(B))
  bt <- function(t) if (t %in% colnames(B)) B[, t] else rep(0, nrow(B))
  out <- cbind(B, psi_EN = bt("E2E") - bt("E2N") - bt("N2E"), psi_MN = bt("M2M") - bt("M2N") - bt("N2M"),
               psi_EM = bt("E2E") + bt("M2M") - bt("E2M") - bt("M2E"))
  out[-seq_len(CONFIG$drop), , drop = FALSE]      # the last 900 of the 1,000 saved samples, as in the paper
}
fits <- list()
if (file.exists(fit_file)) fits$race_adjusted_rrl <- readRDS(fit_file)
m6 <- file.path(Q, "ame", "rev12", "m6rrl.rds")
if (file.exists(m6)) fits$adjusted_rrl <- readRDS(m6)
if (!length(fits)) stop("No fits found: run the fit first.", call. = FALSE)
rows <- list()
for (nm in names(fits)) {
  ch <- draws_of(fits[[nm]])
  mc <- coda::mcmc(ch)
  gz <- tryCatch(coda::geweke.diag(mc)$z, error = function(e) rep(NA_real_, ncol(ch)))
  pos <- colSums(ch > 0); neg <- colSums(ch <= 0)
  rows[[nm]] <- data.frame(model = nm, parameter = colnames(ch), mean = colMeans(ch),
                           lo = apply(ch, 2, quantile, 0.025), hi = apply(ch, 2, quantile, 0.975),
                           B10_positive = ifelse(neg == 0, Inf, pos / neg), ess = as.numeric(coda::effectiveSize(mc)),
                           geweke_z = as.numeric(gz), row.names = NULL)
}
S <- do.call(rbind, rows)
if (all(c("race_adjusted_rrl", "adjusted_rrl") %in% names(fits))) {
  a <- draws_of(fits$adjusted_rrl); r <- draws_of(fits$race_adjusted_rrl)
  for (p in c("psi_EN", "psi_MN", "psi_EM")) {
    d <- a[, p] - r[, p]
    S <- rbind(S, data.frame(model = "adjusted minus race-adjusted (rrl)", parameter = p, mean = mean(d),
                             lo = quantile(d, 0.025), hi = quantile(d, 0.975), B10_positive = NA, ess = NA, geweke_z = NA,
                             row.names = NULL))
    S <- rbind(S, data.frame(model = "share of the adjusted value removed (rrl)", parameter = p, mean = 1 - mean(r[, p]) / mean(a[, p]),
                             lo = NA, hi = NA, B10_positive = NA, ess = NA, geweke_z = NA, row.names = NULL))
  }
}
print(S[S$parameter %in% c("psi_EN", "psi_MN", "psi_EM", "race", "dist", "comm", "mhi"), ], digits = 3, row.names = FALSE)
say("Bayes factors are reported as > 100 above 100 and < 0.01 below 0.01 in the paper (900 samples).")
write.csv(S, file.path(OUT, "network_rrl_summary.csv"), row.names = FALSE)
say("Wrote %s", file.path(OUT, "network_rrl_summary.csv"))
