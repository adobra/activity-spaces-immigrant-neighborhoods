# review7_periods.R  (review 7, F5)
# The comparison of the periods of the day and week (S2 Table S) without the weeks of Thanksgiving and from Christmas to
# New Year. The periods are those of the paper (Pacific time): weekday working hours 9 a.m. to 5 p.m., weekday evenings
# 5 to 10 p.m., weekends and holidays 9 a.m. to 10 p.m., nights 10 p.m. to 9 a.m., with the holidays of the paper
# (November 22 and 23, December 24, 25, and 31, January 1, and January 21). The excluded weeks are November 19 to 25,
# 2018, and December 22, 2018, to January 1, 2019. An interval between pings belongs to the period and the day in which
# it starts.
#
# Step 1, "shards": the ping files are read again in place (streamed from the compressed files; nothing is copied or
#   decompressed to disk), with the filters and the time estimator of the paper (R port of
#   code/pn_weights_from_pings.py: accuracy worse than 100 m dropped, repeated time stamps dropped, isolated jumps above
#   50 m/s dropped, conservative proportional time with a gap threshold of 60 minutes), and the assigned seconds of every
#   device are summed by tract, period, and whether the day lies in the excluded weeks. One file of device-level sums per
#   ping file, outside Dropbox. "check1" runs file 1 only and compares its totals with the shards of the paper.
# Step 2, "combine": relational strengths for each period, over the devices of the main estimates with at least one hour
#   of assigned time in the period, with all days (which must reproduce the period matrices of the paper) and without the
#   excluded weeks.
# Step 3, "check" or "run": the measures of S2 Table S for both versions, with spatial-bootstrap 95% intervals (40
#   clusters, as in S2 Table S): county gap away from home, enclave minus native, excess over the gravity and margin-
#   preserving benchmarks refitted to each period, departures of the trips out, and the log odds ratio of the gravity model
#   with distance, and their differences between periods.
#
# Run from a terminal:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_periods.R check1             # one ping file, a few minutes
#   Rscript code/review7/review7_periods.R shards 30          # all 100 ping files, 30 at a time (under 1 GB each)
#   Rscript code/review7/review7_periods.R combine
#   Rscript code/review7/review7_periods.R check
#   Rscript code/review7/review7_periods.R run 1000 30
# Needs: install.packages(c("data.table", "fixest", "jsonlite"))
# Inputs: the SafeGraph ping files in the folder R7_PINGS (read in place, never copied);
#   ~/safegraph2_data/derived/safegraph_pings/kc_devices.csv; ~/safegraph2_data/derived/review7/
#   kc_tract_raster.bin and .json, shard1_check.csv, theta_397_p0.csv ... (from code/review7/review7_prep.py)
# Outputs: device-level shards in ~/safegraph2_data/derived/review7/periods_shards/ (outside Dropbox);
#   ~/safegraph2_data/derived/review7/theta_397_{all,nohw}_p{0,1,2,3}.csv (relational strengths);
#   Analysis/sensitivity/review7/periods_combine_info.txt, periods_summary.csv, periods_reps_K40.csv

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))
need(c("data.table", "jsonlite", "parallel"))
suppressPackageStartupMessages(library(data.table))
ra <- run_args(1000L, 20L)
# the folder of the SafeGraph ping files (*.csv.gz): R7_PINGS, else SAFEGRAPH_DIR/pings
PING_DIR <- Sys.getenv("R7_PINGS", file.path(Sys.getenv("SAFEGRAPH_DIR", path.expand("~/safegraph2_data")), "pings"))
SHARDS <- file.path(R7$priv7, "periods_shards")
dir.create(SHARDS, showWarnings = FALSE)
if (grepl("dropbox", tolower(SHARDS))) stop("The device-level shards must stay outside Dropbox.", call. = FALSE)

meta <- jsonlite::fromJSON(file.path(R7$priv7, "kc_tract_raster.json"))
GEO <- meta$geoids
RES <- meta$res; XMIN <- meta$xmin; YMIN <- meta$ymin; NROW <- meta$nrow; NCOL <- meta$ncol
TAU <- 3600; ACC_MAX <- 100; SPEED_MAX <- 50; OUT_CODE <- 398L
KX <- cos(47.43 * pi / 180) * 111.32 * 1000; KY <- 110.57 * 1000
DST_END <- 1541322000                   # 2018-11-04 09:00 UTC; Pacific time is UTC-7 before and UTC-8 after
HOLIDAY_DAYS <- as.integer(as.Date(c("2018-11-22", "2018-11-23", "2018-12-24", "2018-12-25", "2018-12-31", "2019-01-01",
                                     "2019-01-21")))
EXCL_DAYS <- as.integer(c(seq(as.Date("2018-11-19"), as.Date("2018-11-25"), by = "day"),
                          seq(as.Date("2018-12-22"), as.Date("2019-01-01"), by = "day")))
local_day <- function(ts) (ts + ifelse(ts < DST_END, -7 * 3600, -8 * 3600)) %/% 86400
periods <- function(ts) {
  loc <- ts + ifelse(ts < DST_END, -7 * 3600, -8 * 3600)
  day <- loc %/% 86400
  hr <- (loc %% 86400) %/% 3600
  wd <- (day + 3) %% 7                  # 1970-01-01 was a Thursday; Monday = 0
  workday <- wd < 5 & !(day %in% HOLIDAY_DAYS)
  p <- rep(3L, length(ts))
  p[workday & hr >= 9 & hr < 17] <- 0L
  p[workday & hr >= 17 & hr < 22] <- 1L
  p[!workday & hr >= 9 & hr < 22] <- 2L
  p
}

# ---- step 1: device-level sums from the ping files --------------------------------------------------------------------
# The ping files are streamed from the compressed files in place, in chunks of 2 million records, and only the pings
# of the devices of the main estimates are kept: nothing is copied or decompressed to disk.
read_pings <- function(path, KC_IDS, chunk = 2000000L) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  cols <- strsplit(readLines(con, n = 1L), ",", fixed = TRUE)[[1]]
  need_cols <- c("UniqueIDs", "latitude", "longitude", "horizontal_accuracy", "utc_timestamp")
  if (!all(need_cols %in% cols)) stop("Unexpected columns in ", basename(path), ": ", paste(cols, collapse = ", "), call. = FALSE)
  what <- rep(list(NULL), length(cols)); names(what) <- cols        # NULL: the field is skipped
  for (k in need_cols) what[[k]] <- 0
  parts <- list()
  repeat {
    x <- scan(con, what = what, sep = ",", nmax = chunk, quiet = TRUE, quote = "", fill = TRUE, multi.line = FALSE,
              na.strings = c("", "NA"))
    m <- length(x$UniqueIDs)
    if (m == 0L) break
    k <- (x$UniqueIDs %in% KC_IDS) & (is.na(x$horizontal_accuracy) | x$horizontal_accuracy <= ACC_MAX)
    if (any(k)) parts[[length(parts) + 1L]] <- data.table(UniqueIDs = x$UniqueIDs[k], latitude = x$latitude[k],
                                                         longitude = x$longitude[k], utc_timestamp = x$utc_timestamp[k])
    rm(x)
    if (m < chunk) break
  }
  if (!length(parts)) return(data.table(UniqueIDs = numeric(0), latitude = numeric(0), longitude = numeric(0),
                                        utc_timestamp = numeric(0)))
  rbindlist(parts)
}
process_file <- function(path, RAS, KC_IDS, overwrite = FALSE) {
  setDTthreads(1L)
  name <- sub("\\.csv\\.gz$", "", basename(path))
  outf <- file.path(SHARDS, paste0(name, ".rds"))
  if (file.exists(outf) && !overwrite) return(sprintf("%s: exists", name))
  t0 <- Sys.time()
  d <- read_pings(path, KC_IDS)
  setorder(d, UniqueIDs, utc_timestamp)
  N <- nrow(d)
  if (N < 3) { saveRDS(data.table(dev = numeric(0), tract = integer(0), p = integer(0), hw = logical(0), sec = numeric(0)), outf)
    return(sprintf("%s: no pings", name)) }
  id <- d$UniqueIDs; ts <- d$utc_timestamp
  dup <- c(FALSE, id[-1] == id[-N] & ts[-1] == ts[-N])
  d <- d[!dup]
  N <- nrow(d)
  id <- d$UniqueIDs; ts <- d$utc_timestamp; la <- d$latitude; lo <- d$longitude
  rm(d)
  same <- id[-1] == id[-N]
  dd <- sqrt(((lo[-1] - lo[-N]) * KX)^2 + ((la[-1] - la[-N]) * KY)^2)
  fast <- same & dd / pmax(ts[-1] - ts[-N], 1) > SPEED_MAX
  spike <- c(FALSE, fast[-length(fast)] & fast[-1], FALSE)
  id <- id[!spike]; ts <- ts[!spike]; la <- la[!spike]; lo <- lo[!spike]
  N <- length(id)
  cc <- floor((lo - XMIN) / RES); rr <- floor((la - YMIN) / RES)
  ok <- cc >= 0 & cc < NCOL & rr >= 0 & rr < NROW
  tr <- rep(-1L, N)
  tr[ok] <- RAS[cbind(rr[ok] + 1, cc[ok] + 1)]
  code <- ifelse(tr >= 0, tr, OUT_CODE)
  same <- id[-1] == id[-N]
  dts <- ts[-1] - ts[-N]
  a <- code[-N]
  st <- same & dts <= TAU & a == code[-1]
  t1 <- ts[-N][st]
  out <- data.table(dev = id[-N][st], tract = a[st], p = periods(t1), hw = local_day(t1) %in% EXCL_DAYS, sec = dts[st])
  out <- out[, .(sec = sum(sec)), by = .(dev, tract, p, hw)]
  saveRDS(out, outf)
  sprintf("%s: %d pings, %d device-tract-period sums, %.0f s", name, N, nrow(out),
          as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
ping_files <- function() {
  f <- list.files(PING_DIR, pattern = "^[0-9]+\\.csv\\.gz$", full.names = TRUE)
  f[order(as.integer(sub("\\.csv\\.gz$", "", basename(f))))]
}
load_static <- function() {
  RAS <- matrix(readBin(file.path(R7$priv7, "kc_tract_raster.bin"), what = "integer", n = NROW * NCOL, size = 4,
                        endian = "little"), nrow = NROW, ncol = NCOL, byrow = TRUE)
  kc <- fread(file.path(R7$private, "safegraph_pings", "kc_devices.csv"),
              colClasses = c(UniqueIDs = "numeric", home_tract = "character"), integer64 = "double")
  kc <- kc[home_tract %in% GEO]
  list(RAS = RAS, KC_IDS = as.numeric(kc$UniqueIDs), HOME0 = match(kc$home_tract, GEO) - 1L)
}
if (ra$mode %in% c("shards", "check1")) {
  st <- load_static()
  files <- ping_files()
  say("%d ping files in %s", length(files), PING_DIR)
  if (ra$mode == "check1") {
    f1 <- files[basename(files) == "1.csv.gz"]          # the shard of the paper that review7_prep.py summarized
    if (length(f1) != 1) stop("Ping file 1.csv.gz not found in ", PING_DIR, call. = FALSE)
    msg <- process_file(f1, st$RAS, st$KC_IDS, overwrite = TRUE)
    say("%s", msg)
    x <- readRDS(file.path(SHARDS, "1.rds"))
    ref <- read.csv(file.path(R7$priv7, "shard1_check.csv"))
    mine <- x[, .(seconds_kc = sum(sec[tract < 398]), seconds_out = sum(sec[tract == 398])), by = p][order(p)]
    cmp <- merge(ref[, c("period", "seconds_kc", "seconds_out")], setnames(mine, "p", "period"), by = "period",
                 suffixes = c("_paper", "_R"))
    print(cmp)
    rel <- max(abs(c(cmp$seconds_kc_R / cmp$seconds_kc_paper, cmp$seconds_out_R / cmp$seconds_out_paper) - 1))
    say("Largest relative difference from the shard of the paper: %.2e", rel)
    if (rel < 1e-4) say("File 1 reproduces the shard of the paper. Run the 'shards' step next.") else {
      say("File 1 does NOT reproduce the shard of the paper: stop here and let Claude know.")
      quit(save = "no", status = 1)
    }
    quit(save = "no")
  }
  W <- if (length(ra$args) >= 2) as.integer(ra$args[2]) else 30L
  say("Processing the ping files with %d workers, started %s", W, format(Sys.time(), "%H:%M"))
  res <- parallel::mclapply(files, function(f) { m <- process_file(f, st$RAS, st$KC_IDS); message(m); m },
                            mc.cores = W, mc.preschedule = FALSE)
  say("Done: %d files; %d failed", length(res), sum(vapply(res, function(m) inherits(m, "try-error"), TRUE)))
  quit(save = "no")
}

# ---- step 2: relational strengths by period ------------------------------------------------------------------------------
theta_file <- function(v, q) file.path(R7$priv7, sprintf("theta_397_%s_p%d.csv", v, q))
if (ra$mode == "combine") {
  st <- load_static()
  files <- list.files(SHARDS, pattern = "\\.rds$", full.names = TRUE)
  if (length(files) != length(ping_files())) stop("Shards missing: run the 'shards' step until every file is done.", call. = FALSE)
  ng <- length(GEO)
  S <- list(); NQ <- list()
  for (v in c("all", "nohw")) { S[[v]] <- lapply(1:4, function(q) matrix(0, ng, ng)); NQ[[v]] <- lapply(1:4, function(q) numeric(ng)) }
  for (f in files) {
    x <- readRDS(f)
    if (!nrow(x)) next
    x[, h := st$HOME0[match(dev, st$KC_IDS)]]
    x <- x[!is.na(h) & tract < 398]
    okd <- x[, .(kc = sum(sec)), by = dev][kc >= 3600, dev]
    x <- x[dev %in% okd]
    for (v in c("all", "nohw")) {
      y <- if (v == "all") x else x[hw == FALSE]
      y <- y[, .(sec = sum(sec)), by = .(dev, h, tract, p)]
      y[, tq := sum(sec), by = .(dev, p)]
      y <- y[tq >= 3600]
      for (q in 0:3) {
        yq <- y[p == q]
        if (!nrow(yq)) next
        w <- yq[, .(w = sum(sec / tq)), by = .(h, tract)]
        ix <- cbind(w$h + 1, w$tract + 1)
        S[[v]][[q + 1]][ix] <- S[[v]][[q + 1]][ix] + w$w
        nd <- unique(yq[, .(dev, h)])[, .N, by = h]
        NQ[[v]][[q + 1]][nd$h + 1] <- NQ[[v]][[q + 1]][nd$h + 1] + nd$N
      }
    }
  }
  ixp <- match(ids, GEO)
  info <- c(sprintf("Combined %d shards, %s", length(files), format(Sys.time(), "%Y-%m-%d %H:%M")))
  for (v in c("all", "nohw")) for (q in 0:3) {
    M <- S[[v]][[q + 1]] / pmax(NQ[[v]][[q + 1]], 1)
    M <- M[ixp, ixp]
    out <- data.frame(home_tract10 = ids, M, check.names = FALSE)
    names(out) <- c("home_tract10", ids)
    write.csv(out, theta_file(v, q), row.names = FALSE)
    line <- sprintf("%s, period %d: %d devices", v, q, sum(NQ[[v]][[q + 1]][ixp]))
    if (v == "all") {
      ref <- read_theta(file.path(R7$priv7, sprintf("theta_397_p%d.csv", q)), ids)
      line <- sprintf("%s; largest absolute difference from the matrix of the paper %.2e", line, max(abs(M - ref)))
    }
    info <- c(info, line)
  }
  writeLines(info, file.path(R7$out, "periods_combine_info.txt"))
  say("%s", paste(info, collapse = "\n"))
  say("Devices by period in the paper (S2 Table S): 48,327, 42,305, 44,162, 51,904.")
  quit(save = "no")
}

# ---- step 3: measures by period and their spatial-bootstrap intervals ---------------------------------------------------
need(c("splines", "fixest"))
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)
VERS <- c("all", "nohw"); PER <- c("work", "evening", "weekend", "night")
OBS <- list(); MARG <- list()
for (v in VERS) for (q in 0:3) {
  if (!file.exists(theta_file(v, q))) stop("Run the 'combine' step first.", call. = FALSE)
  key <- sprintf("%s_%s", v, PER[q + 1])
  Y <- rowshares(read_theta(theta_file(v, q), ids))
  MATS[[paste0("Y_", key)]] <- Y
  A <- away_shares(Y)
  MATS[[paste0("A_", key)]] <- A
  OBS[[key]] <- as.vector(A %*% pi_)
  MARG[[key]] <- list(R = rowSums(Y * offd), C = colSums(Y * offd))
}
KEYS <- names(OBS)
GRAV <- c(NSg, "LPOP", "LJOBS")
COLS <- unique(c(paste0("Y_", KEYS), paste0("A_", KEYS), INTER, GRAV))
stats_fun <- function(idx, ab) {
  df <- pairs_df(ab, idx, COLS)
  tE <- typ[idx]
  res <- c()
  for (key in KEYS) {
    o <- OBS[[key]]
    res[paste0(key, "_gap")] <- gap(o, idx)
    res[paste0(key, "_EN")] <- 100 * (mean_if(o[idx], tE == "E") - mean_if(o[idx], tE == "N"))
    b <- fit_for_prediction(df, paste0("A_", key), GRAV, "fo", paste0("grav_", key))
    if (!is.null(b)) {
      Eb <- as.vector(predict_shares(b, GRAV) %*% pi_)
      dep <- 100 * (o - Eb)
      res[paste0(key, "_excess_grav")] <- gap(o, idx) - gap(Eb, idx)
      res[paste0(key, "_dep_grav_E")] <- mean_if(dep[idx], tE == "E")
      res[paste0(key, "_dep_grav_N")] <- mean_if(dep[idx], tE == "N")
    }
    b <- fit_for_prediction(df, paste0("Y_", key), c(INTER, NSg), "fo + fd", paste0("flow_", key))
    if (!is.null(b)) {
      res[paste0(key, "_psi_EN")] <- b[["E2E"]]
      Eta <- matrix(0, n, n)
      for (nm in NSg) Eta <- Eta + b[[nm]] * MATS[[nm]]
      W0 <- exp(Eta - max(Eta[offd])); W0[!offd] <- 0
      Wm <- ipf(W0, MARG[[key]]$R, MARG[[key]]$C)
      Eb <- as.vector((Wm / rowSums(Wm)) %*% pi_)
      res[paste0(key, "_excess_mp")] <- gap(o, idx) - gap(Eb, idx)
    }
  }
  for (v in VERS) for (m in c("gap", "EN", "excess_grav", "excess_mp", "psi_EN")) {
    g <- function(p) { nm <- sprintf("%s_%s_%s", v, p, m); if (nm %in% names(res)) res[[nm]] else NA_real_ }
    res[sprintf("%s_diff_evening_work_%s", v, m)] <- g("evening") - g("work")
    res[sprintf("%s_diff_weekend_work_%s", v, m)] <- g("weekend") - g("work")
    res[sprintf("%s_diff_night_work_%s", v, m)] <- g("night") - g("work")
    res[sprintf("%s_diff_weekend_evening_%s", v, m)] <- g("weekend") - g("evening")
  }
  res
}
t0 <- Sys.time()
STORE <- TRUE
full <- stats_fun(seq_len(n), all_pairs)
STORE <- FALSE
say("Full data: %d statistics in %.0f seconds", length(full), as.numeric(difftime(Sys.time(), t0, units = "secs")))
show <- c(sprintf("all_%s_gap", PER), sprintf("nohw_%s_gap", PER), "all_diff_weekend_work_gap", "nohw_diff_weekend_work_gap",
          "all_diff_evening_work_gap", "nohw_diff_evening_work_gap")
print(round(full[show], 3))
say("Published (S2 Table S, all days): gap 1.73, 1.95, 1.98, 1.89; weekends minus working hours 0.25; evenings minus working hours 0.22.")
runs <- if (ra$mode == "check") list(K40 = 2L) else list(K40 = ra$B)
S <- spatial_bootstrap(stats_fun, full, runs, if (ra$mode == "check") 1L else ra$workers, tag = "periods",
                       save_reps = ra$mode == "run")
if (ra$mode == "run") {
  write.csv(S, file.path(R7$out, "periods_summary.csv"), row.names = FALSE)
  say("Wrote %s", file.path(R7$out, "periods_summary.csv"))
} else {
  print(S[S$statistic %in% show, ], digits = 3)
  say("Check finished. If both test replicates have all statistics, start the full run.")
}
