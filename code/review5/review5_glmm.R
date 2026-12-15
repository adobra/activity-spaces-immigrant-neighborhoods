# review5_glmm.R
# A zero-aware counterpart of the network regression (review 5): a Tweedie mixed model of the relational strengths on
# their original scale, with crossed random effects for origin and destination tracts and a random effect for each
# unordered pair (reciprocity). Unlike the tobit model, it needs no censoring floor, and pairs with little time carry
# little weight. The fixed effects are those of model (6) of the paper (and model (6) with the racial and ethnic
# dissimilarity), so the log odds ratios are computed from the coefficients of the types of tract pairs as in Eq (7).
#
# Outcome: y_jk = n_j * theta_jk, the number of devices' worth of time that tract j's residents spend in tract k
# (n_j: devices of tract j), with offset log(n_j), so that exp(linear predictor) is on the scale of theta.
#
# Run from a terminal, in the repository folder (each fit can take from several minutes to about an hour):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review5/review5_glmm.R            # four fits: models (6) and (6) + dissimilarity, with and without
#                                                  # the pair effect
# Needs the glmmTMB package:  install.packages("glmmTMB")
# Inputs: theta_397.csv (outside Dropbox), Analysis/ame/inputs/*, Analysis/sensitivity/review5/inputs/*,
#         Data/acs/B03002_acs5_2019_tracts_53033.csv
# Outputs: Analysis/sensitivity/review5/glmm_summary.csv, glmm_run_info.txt; fits in
#          ~/safegraph2_data/derived/review5/glmm/ (outside Dropbox)

CONFIG <- list(
  project = Sys.getenv("R5_PROJECT", Sys.getenv("PROJECT_DIR", getwd())),
  private = Sys.getenv("R5_PRIVATE", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "derived")),
  threads = 4
)
if (!requireNamespace("glmmTMB", quietly = TRUE)) stop("Install the glmmTMB package first: install.packages(\"glmmTMB\")", call. = FALSE)
suppressPackageStartupMessages(library(glmmTMB))
P <- CONFIG$project
OUT <- file.path(P, "Analysis", "sensitivity", "review5")
FITS <- file.path(CONFIG$private, "review5", "glmm")
dir.create(FITS, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf(...))

raw <- read.csv(file.path(CONFIG$private, "ame", "theta_397.csv"), check.names = FALSE, colClasses = "character")
ids <- raw[[1]]
n <- length(ids)
theta <- matrix(as.numeric(as.matrix(raw[, -1])), n, n, dimnames = list(ids, ids))
INP <- file.path(P, "Analysis", "ame", "inputs")
nod <- read.csv(file.path(INP, "nodal_covariates.csv"), colClasses = c(tract10 = "character", group = "character"))
nod <- nod[match(ids, nod$tract10), ]
trk <- read.csv(file.path(OUT, "inputs", "tracts_review5.csv"), colClasses = c(tract10 = "character"))
trk <- trk[match(ids, trk$tract10), ]
dy <- read.csv(file.path(OUT, "inputs", "dyads_review5.csv.gz"), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
o <- match(dy$home_tract10, ids); d <- match(dy$dest_tract10, ids)
stopifnot(!anyNA(o), !anyNA(d), length(o) == n * (n - 1))
zs <- function(x) (x - mean(x)) / sd(x)
lab <- c(enclave = "E", mixed = "M", native = "N")[nod$group]
df <- data.frame(o = factor(o), d = factor(d), dyad = factor(paste(pmin(o, d), pmax(o, d))),
                 y = trk$devices[o] * theta[cbind(o, d)], lnn = log(trk$devices[o]),
                 dist = zs(log(pmax(dy$dist_km, 0.1))), comm = zs(log1p(dy$commuters)), race = zs(dy$race_diss),
                 land = zs(log(nod$land_km2))[d], dens = zs(log(nod$density))[d], mhi = zs(log(nod$mhi))[d],
                 transit = zs(log1p(nod$transit_freq))[d])
pt <- paste0(lab[o], "2", lab[d])
types <- c("M2N", "E2N", "N2M", "M2M", "E2M", "N2E", "M2E", "E2E")
for (t in types) df[[t]] <- as.numeric(pt == t)
base <- paste(c(types, "dist", "comm", "land", "dens", "mhi", "transit"), collapse = " + ")
MODELS <- list(
  m6_pair   = paste("y ~", base, "+ offset(lnn) + (1 | o) + (1 | d) + (1 | dyad)"),
  m6r_pair  = paste("y ~", base, "+ race + offset(lnn) + (1 | o) + (1 | d) + (1 | dyad)"),
  m6_nopair = paste("y ~", base, "+ offset(lnn) + (1 | o) + (1 | d)"),
  m6r_nopair = paste("y ~", base, "+ race + offset(lnn) + (1 | o) + (1 | d)"))
L <- list(psi_EN = c(E2E = 1, E2N = -1, N2E = -1), psi_MN = c(M2M = 1, M2N = -1, N2M = -1),
          psi_EM = c(E2E = 1, M2M = 1, E2M = -1, M2E = -1))
rows <- list(); info <- c()
for (m in names(MODELS)) {
  ff <- file.path(FITS, paste0(m, ".rds"))
  if (file.exists(ff)) {
    fit <- readRDS(ff)
  } else {
    say("%s: started %s", m, format(Sys.time(), "%H:%M"))
    t0 <- Sys.time()
    fit <- tryCatch(glmmTMB(as.formula(MODELS[[m]]), family = tweedie(link = "log"), data = df,
                            control = glmmTMBControl(parallel = CONFIG$threads,
                                                     optCtrl = list(iter.max = 2000, eval.max = 2000))),
                    error = function(e) e)
    if (inherits(fit, "error")) { say("%s: FAILED: %s", m, conditionMessage(fit)); info <- c(info, sprintf("%s failed: %s", m, conditionMessage(fit))); next }
    attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    saveRDS(fit, ff)
    say("%s: done in %.1f minutes", m, attr(fit, "minutes"))
  }
  b <- fixef(fit)$cond
  V <- vcov(fit)$cond
  for (nm in names(L)) {
    cv <- setNames(rep(0, length(b)), names(b)); cv[names(L[[nm]])] <- L[[nm]]
    est <- sum(cv * b); se <- sqrt(as.numeric(t(cv) %*% V %*% cv))
    rows[[paste(m, nm)]] <- data.frame(model = m, term = nm, estimate = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
  }
  for (nm in intersect(c("dist", "comm", "race", "transit", "mhi", "dens", "land"), names(b))) {
    se <- sqrt(V[nm, nm])
    rows[[paste(m, nm)]] <- data.frame(model = m, term = nm, estimate = b[[nm]], se = se, lo = b[[nm]] - 1.96 * se, hi = b[[nm]] + 1.96 * se)
  }
  pw <- tryCatch(family_params(fit), error = function(e) NA)
  info <- c(info, sprintf("%s: converged %s, Tweedie power %s, dispersion %.3g, minutes %s", m,
                          isTRUE(fit$fit$convergence == 0), paste(round(unlist(pw), 3), collapse = " "), sigma(fit),
                          format(round(attr(fit, "minutes"), 1))))
}
if (length(rows)) write.csv(do.call(rbind, rows), file.path(OUT, "glmm_summary.csv"), row.names = FALSE)
writeLines(c(sprintf("Run finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("%s; glmmTMB %s", R.version.string, as.character(utils::packageVersion("glmmTMB"))), info),
           file.path(OUT, "glmm_run_info.txt"))
say("%s", paste(info, collapse = "\n"))
