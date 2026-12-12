#!/usr/bin/env Rscript
# =============================================================================
# download_data.R  (version 3)
#
# Downloads the public data behind "Beyond the immigrant enclave" (activity
# spaces of King County residents, SafeGraph pings Oct 2018 - Jan 2019) and,
# optionally, the data suggested for extending the paper.
#
# Run from Terminal:
#   Rscript download_data.R                     # replication + extension files (CONFIG default)
#   Rscript download_data.R --only=acs,tiger,lodes,gtfs   # replication files only
#   Rscript download_data.R --dest=~/sg2_data   # choose the destination folder
#   Rscript download_data.R --only=acs,lodes    # run only some sections
#   Rscript download_data.R --overwrite         # re-download files that are already there
# Or open it in RStudio and click Source (it uses the CONFIG settings below).
#
# Sections
#   replication: acs, tiger, lodes, gtfs
#   extensions : acs_ext, lodes_ext, cenpop, sld, schools, pums, xwalk, osm, socialcap
#
# Connections
#   The script first tests the Census servers it needs and prints what worked.
#   Every download tries R's built-in downloader, then the system's curl over
#   HTTP/1.1, and, for files on www2.census.gov, the Census FTP mirror
#   (ftp2.census.gov). Census servers have at times rejected or broken
#   requests from R and curl, which is why there are fallbacks.
#
# API keys (put them in ~/.Renviron; the script re-reads that file each run):
#   CENSUS_API_KEY       Required for the ACS tables: since May 12, 2026 the Census
#                        API answers data requests without a key with a "Missing
#                        Key" page. Free key: https://api.census.gov/data/key_signup.html
#   TRANSITLAND_API_KEY  Needed for the 2018-19 GTFS feeds. Any key can list the
#                        archived versions; downloading an archived version needs
#                        a Transitland plan that allows it (see GTFS_HELP below).
#
# Output, inside the destination folder
#   manifest.csv          one row per file: status, path, source URL, size, MD5, time
#   MANUAL_DOWNLOADS.txt  data that needs a license or a sign-in
#   FAILED_DOWNLOADS.txt  (only if something failed) URL -> where to save it,
#                         so you can fetch it in a browser instead
#
# Files go to the project's Data folder (the default dest below). Keep them out
# of the Overleaf folder, which holds only the LaTeX files. Re-running skips files
# already downloaded, so it is safe to run again after a failure.
# =============================================================================

if (getRversion() < "3.6.0") stop("This script needs R 3.6 or newer.")
if (file.exists("~/.Renviron")) try(readRenviron("~/.Renviron"), silent = TRUE)  # pick up keys added since R started

# ---- CONFIG (command-line flags override these) -----------------------------
CONFIG <- list(
  dest       = "Data",
  extensions = TRUE,               # TRUE = replication + extension files; FALSE = replication only
  only       = character(0),      # e.g. c("acs", "lodes")
  overwrite  = FALSE
)

args <- commandArgs(trailingOnly = TRUE)
flag_value <- function(name) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else NULL
}
if (!is.null(flag_value("dest"))) CONFIG$dest <- flag_value("dest")
if (!is.null(flag_value("only"))) CONFIG$only <- strsplit(flag_value("only"), ",")[[1]]
if ("--extensions" %in% args) CONFIG$extensions <- TRUE
if ("--overwrite"  %in% args) CONFIG$overwrite  <- TRUE

DEST <- normalizePath(path.expand(CONFIG$dest), mustWork = FALSE)
if (grepl("overleaf", DEST, ignore.case = TRUE) && !("--force" %in% args))
  stop("The destination is inside an Overleaf folder:\n  ", DEST,
       "\nThe data would sync into the Overleaf project. Pick another --dest (or add --force).")
dir.create(DEST, recursive = TRUE, showWarnings = FALSE)

SECTIONS_REPL <- c("acs", "tiger", "lodes", "gtfs")
SECTIONS_EXT  <- c("acs_ext", "lodes_ext", "cenpop", "sld", "schools", "pums", "xwalk", "osm", "socialcap")
RUN <- if (length(CONFIG$only)) trimws(CONFIG$only) else c(SECTIONS_REPL, if (CONFIG$extensions) SECTIONS_EXT)
bad <- setdiff(RUN, c(SECTIONS_REPL, SECTIONS_EXT))
if (length(bad)) stop("Unknown section(s): ", paste(bad, collapse = ", "))

options(timeout = max(3600, getOption("timeout")))  # large files need more than R's 60-second default

if (any(c("acs", "acs_ext", "gtfs") %in% RUN) && !requireNamespace("jsonlite", quietly = TRUE)) {
  message("Installing the 'jsonlite' package (used to read the Census and Transitland API replies)...")
  tryCatch(install.packages("jsonlite", repos = "https://cloud.r-project.org"),
           error = function(e) stop("Couldn't install jsonlite. Run install.packages('jsonlite') in R, then re-run.",
                                    call. = FALSE))
}

# ---- study constants ---------------------------------------------------------
STATE       <- "53"               # Washington
COUNTY      <- "033"              # King County
ACS_YEAR    <- 2019               # ACS 2015-2019 5-year, as in the paper
LODES_YEARS <- c(2018L, 2019L)    # the paper doesn't say which LODES year; get both
WINDOW      <- as.Date(c("2018-10-31", "2019-01-31"))  # SafeGraph observation window
WINDOW_DAYS <- as.integer(diff(WINDOW)) + 1L
TL_FETCHED  <- c(after = "2017-06-01T00:00:00Z", before = "2019-06-30T00:00:00Z")  # GTFS versions to consider

ACS_REPL <- c(
  B05012 = "nativity (foreign-born share)",
  B01003 = "total population",
  B19013 = "median household income")
ACS_EXT <- c(
  B03002 = "Hispanic or Latino origin by race",
  B05002 = "place of birth by nativity and citizenship",
  B05005 = "year of entry by nativity and citizenship",
  B05006 = "country of birth of the foreign-born",
  C16002 = "household language by limited-English status",
  B15003 = "educational attainment, age 25+",
  B08201 = "household size by vehicles available",
  B08301 = "means of transportation to work",
  B28001 = "types of computers in household (incl. smartphones)")

# LODES7 is on 2010 census blocks, which nest in the 2019 TIGER tracts used in the paper.
LODES <- "https://lehd.ces.census.gov/data/lodes/LODES7"

TL_FEEDS <- c(  # Transitland feed IDs
  "f-c23-metrokingcounty"        = "King County Metro (feed also carries Seattle Streetcar, Water Taxi, Link, some ST Express)",
  "f-c23-soundtransit"           = "Sound Transit (Link, Sounder, ST Express)",
  "f-c28-washingtonstateferries" = "Washington State Ferries")

# Small files used to test each Census server before the real downloads.
PROBES <- c(
  "www2.census.gov"     = "https://www2.census.gov/geo/docs/reference/cenpop2010/CenPop2010_Mean_US.txt",
  "lehd.ces.census.gov" = "https://lehd.ces.census.gov/data/lodes/LODES7/wa/version.txt",
  "api.census.gov"      = "https://api.census.gov/data/2019/acs/acs5/groups/B01003.json")
SECTION_HOSTS <- c(acs = "api.census.gov", acs_ext = "api.census.gov",
                   tiger = "www2.census.gov", cenpop = "www2.census.gov",
                   pums = "www2.census.gov", xwalk = "www2.census.gov",
                   lodes = "lehd.ces.census.gov", lodes_ext = "lehd.ces.census.gov")

# ---- helpers -----------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
redact <- function(u) gsub("([?&](api)?key=)[^&'\" ]+", "\\1REDACTED", u)
rel    <- function(f) if (is.na(f)) NA_character_ else sub(paste0(DEST, "/"), "", f, fixed = TRUE)

MANIFEST <- list()
MANUAL   <- character(0)

log_row <- function(section, url, file, status, note = "") {
  have <- !is.na(file) && file.exists(file)
  MANIFEST[[length(MANIFEST) + 1]] <<- data.frame(
    section = section, status = status, file = rel(file), url = redact(url),
    bytes = if (have) file.size(file) else NA_real_,
    md5   = if (have) unname(tools::md5sum(file)) else NA_character_,
    note  = note, time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE)
  cat(sprintf("  %-12s %s%s\n", status, if (have) rel(file) else redact(url),
              if (nzchar(note)) paste0("  [", note, "]") else ""))
}

# ---- downloading, with fallbacks -------------------------------------------------
HAVE_CURL   <- nzchar(Sys.which("curl"))
HOST_METHOD <- new.env()   # server -> download method that worked
HOST_DEAD   <- new.env()   # server -> errors, if the connection check failed every method

host_of    <- function(url) sub("^[A-Za-z]+://([^/:?]+).*$", "\\1", url)
ftp_mirror <- function(url) sub("^https://www2\\.census\\.gov/", "ftp://ftp2.census.gov/", url)

methods_for <- function(url) {
  h <- host_of(url)
  m <- c("libcurl", if (HAVE_CURL) "curl", if (h == "www2.census.gov") "ftp")
  unique(c(get0(h, envir = HOST_METHOD, inherits = FALSE), m))
}

# One attempt with one method. Returns list(ok = TRUE/FALSE, err = message).
try_download <- function(url, dest, method, quiet = TRUE, probe = FALSE) {
  err <- ""
  old <- options(timeout = if (probe) 30 else max(3600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  ok <- tryCatch({
    st <- switch(method,
      libcurl = utils::download.file(url, dest, method = "libcurl", quiet = quiet, mode = "wb"),
      ftp     = utils::download.file(ftp_mirror(url), dest, method = "libcurl", quiet = quiet, mode = "wb"),
      curl    = utils::download.file(url, dest, method = "curl", quiet = quiet, mode = "wb",
                                     extra = c("-L", "--fail", "--http1.1", "--connect-timeout", "30",
                                               if (probe) c("--max-time", "30"))))
    st == 0 && isTRUE(file.size(dest) > 0)
  },
  warning = function(w) { err <<- conditionMessage(w); FALSE },
  error   = function(e) { err <<- conditionMessage(e); FALSE })
  list(ok = isTRUE(ok), err = redact(err))
}

# Tests each Census server the chosen sections need, and remembers what worked.
check_connections <- function(hosts) {
  if (!length(hosts)) return(invisible())
  cat("Connection check:\n")
  for (h in hosts) {
    tmp <- tempfile()
    notes <- character(0)
    worked <- NULL
    for (m in methods_for(PROBES[[h]])) {
      r <- try_download(PROBES[[h]], tmp, m, probe = TRUE)
      notes <- c(notes, if (r$ok) paste(m, "ok") else sprintf("%s failed (%s)", m, r$err))
      if (r$ok) { worked <- m; break }
    }
    unlink(tmp)
    if (is.null(worked)) {
      assign(h, paste(notes, collapse = "; "), envir = HOST_DEAD)
    } else {
      assign(h, worked, envir = HOST_METHOD)
    }
    cat(sprintf("  %-20s %s\n", h, paste(notes, collapse = "; ")))
  }
  if (length(ls(HOST_DEAD)))
    cat("  Couldn't reach ", paste(ls(HOST_DEAD), collapse = ", "),
        " by any route; files from there will be marked FAILED.\n",
        "  The messages above say why. Everything else still runs.\n", sep = "")
  invisible()
}

# TRUE if a file starts like JSON (an API can answer with a web page instead).
is_json_file <- function(f) {
  if (!file.exists(f) || !isTRUE(file.size(f) > 0)) return(FALSE)
  isTRUE(grepl("^\\s*[\\[{]", readChar(f, 200, useBytes = TRUE), perl = TRUE, useBytes = TRUE))
}
html_title <- function(f) {
  txt <- paste(readLines(f, n = 40, warn = FALSE), collapse = " ")
  m <- regmatches(txt, regexpr("<title>[^<]*</title>", txt))
  if (length(m)) trimws(gsub("</?title>", "", m)) else "not the expected file"
}

# Download `url` to `file` through a .part file. Skips files already present,
# falls back through the download methods, and logs the result in the manifest.
# `validate`, if given, checks the content: a file failing it (e.g. an error page
# saved by an earlier run) is downloaded again, and a reply failing it is refused.
fetch <- function(url, file, section, note = "", log_fail = TRUE, big = FALSE, validate = NULL) {
  if (!CONFIG$overwrite && file.exists(file) && isTRUE(file.size(file) > 0)) {
    if (is.null(validate) || validate(file)) {
      log_row(section, url, file, "present", note)
      return(TRUE)
    }
    unlink(file)
  }
  h <- host_of(url)
  if (!is.null(get0(h, envir = HOST_DEAD, inherits = FALSE))) {
    if (log_fail) log_row(section, url, file, "FAILED", trimws(paste(note, "| server unreachable in the connection check")))
    return(FALSE)
  }
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  if (big) cat("  (large file, this can take a few minutes)", basename(file), "\n")
  part <- paste0(file, ".part")
  errs <- character(0)
  refused <- FALSE
  for (m in methods_for(url)) {
    for (attempt in 1:2) {
      r <- try_download(url, part, m, quiet = !big)
      if (r$ok && !is.null(validate) && !validate(part)) {
        r <- list(ok = FALSE, err = paste0("the server sent a web page instead of data: \"", html_title(part), "\""))
        refused <- TRUE                                       # the same answer would come back every time
      }
      if (r$ok) {
        file.rename(part, file)
        assign(h, m, envir = HOST_METHOD)
        log_row(section, url, file, "downloaded", if (m == "libcurl") note else trimws(paste(note, "| via", m)))
        return(TRUE)
      }
      errs <- c(errs, paste0(m, ": ", r$err))
      if (refused || grepl("\\b4\\d\\d\\b", r$err, perl = TRUE)) break   # retrying won't help
      if (attempt < 2) Sys.sleep(3)
    }
    if (refused) break
  }
  unlink(part)
  if (log_fail) log_row(section, url, file, "FAILED", trimws(paste(note, "|", paste(unique(errs), collapse = " / "))))
  FALSE
}

# Downloads a JSON reply (API calls) and parses it; NULL on failure.
get_json <- function(url) {
  tmp <- tempfile(fileext = ".json")
  on.exit(unlink(tmp), add = TRUE)
  for (m in methods_for(url)) {
    r <- try_download(url, tmp, m)
    if (r$ok) {
      assign(host_of(url), m, envir = HOST_METHOD)
      return(tryCatch(jsonlite::fromJSON(tmp), error = function(e) NULL))
    }
    if (grepl("\\b4\\d\\d\\b", r$err, perl = TRUE)) break
  }
  NULL
}

# ---- ACS 2015-2019 5-year, King County tracts (Census API) -------------------
# Saves the raw API reply (JSON) and a CSV with GEOID, NAME, estimates (E) and
# margins of error (M). ACS "not available" codes (e.g. -666666666) become NA.
# A *_labels.csv next to each table explains its columns.
acs_json_to_csv <- function(raw, labels_json, csv) {
  m  <- jsonlite::fromJSON(raw)
  df <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
  names(df) <- m[1, ]
  df$GEOID <- paste0(df$state, df$county, df$tract)
  vals <- grep("^[BC][0-9]{5}[A-Z]?_[0-9]{3}[EM]$", names(df), value = TRUE)
  df[vals] <- lapply(df[vals], function(x) {
    x <- suppressWarnings(as.numeric(x))
    x[!is.na(x) & x <= -111111111] <- NA
    x
  })
  write.csv(df[c(intersect(c("GEOID", "NAME"), names(df)), vals)], csv, row.names = FALSE, na = "")
  if (file.exists(labels_json)) {
    v <- jsonlite::fromJSON(labels_json, simplifyVector = FALSE)$variables
    labs <- data.frame(variable = names(v),
                       label    = vapply(v, function(x) x$label %||% NA_character_, ""),
                       stringsAsFactors = FALSE)
    labs <- labs[labs$variable %in% vals, , drop = FALSE]
    write.csv(labs[order(labs$variable), ], sub("\\.csv$", "_labels.csv", csv), row.names = FALSE)
  }
  nrow(df)
}

CENSUS_HELP <- c(
  "ACS tables (Census API): data requests need a free key since May 12, 2026.",
  "  1. Request one at https://api.census.gov/data/key_signup.html (it comes by email; activate it there).",
  "  2. Add the line CENSUS_API_KEY=your_key to ~/.Renviron (in R: file.edit('~/.Renviron')), and save.",
  "  3. Run the script again; it skips everything already downloaded.")

acs_section <- function(tables, section) {
  key  <- Sys.getenv("CENSUS_API_KEY")
  base <- sprintf("https://api.census.gov/data/%d/acs/acs5", ACS_YEAR)
  geo  <- c(sprintf("for=tract:*&in=state:%s%%20county:%s", STATE, COUNTY),  # two spellings of the same
            sprintf("for=tract:*&in=state:%s&in=county:%s", STATE, COUNTY))   # query; the 2nd is a fallback
  if (!nzchar(key) && !any(grepl("CENSUS_API_KEY", MANUAL, fixed = TRUE))) MANUAL <<- c(MANUAL, CENSUS_HELP)
  for (tb in names(tables)) {
    stem <- sprintf("%s_acs5_%d_tracts_%s%s", tb, ACS_YEAR, STATE, COUNTY)
    raw  <- file.path(DEST, "acs", "raw", paste0(stem, ".json"))
    labels_json <- file.path(DEST, "acs", "raw", sprintf("%s_acs5_%d_variables.json", tb, ACS_YEAR))
    fetch(sprintf("%s/groups/%s.json", base, tb), labels_json, section,
          note = paste(tb, "variable labels"), validate = is_json_file)   # labels need no key
    if (!nzchar(key)) {
      if (file.exists(raw) && !is_json_file(raw)) unlink(raw)   # e.g. a "Missing Key" page from an earlier run
      if (!is_json_file(raw)) {
        log_row(section, NA, raw, "SKIPPED", paste(tb, "- no CENSUS_API_KEY; the Census API requires one"))
        next
      }
    }
    ok <- FALSE
    for (i in seq_along(geo)) {
      url <- sprintf("%s?get=group(%s)&%s%s", base, tb, geo[i],
                     if (nzchar(key)) paste0("&key=", key) else "")
      ok <- fetch(url, raw, section, note = paste(tb, tables[[tb]], sep = ": "),
                  log_fail = (i == length(geo)), validate = is_json_file)
      if (ok) break
    }
    if (ok) {
      csv <- file.path(DEST, "acs", paste0(stem, ".csv"))
      n <- tryCatch(acs_json_to_csv(raw, labels_json, csv),
                    error = function(e) { log_row(section, NA, raw, "PARSE FAILED", conditionMessage(e)); NA })
      if (!is.na(n)) cat(sprintf("  %-12s %s (%d tracts)\n", "-> csv", rel(csv), n))
    }
    Sys.sleep(0.3)
  }
  invisible()
}

# ---- TIGER/Line 2019 tracts ----------------------------------------------------
sec_tiger <- function() {
  url <- "https://www2.census.gov/geo/tiger/TIGER2019/TRACT/tl_2019_53_tract.zip"
  zip <- file.path(DEST, "tiger", basename(url))
  if (fetch(url, zip, "tiger", note = "2019 TIGER/Line tracts, WA (2010-vintage boundaries)"))
    utils::unzip(zip, exdir = file.path(DEST, "tiger", "tl_2019_53_tract"))
  invisible()
}

# ---- LODES7 (Washington) -------------------------------------------------------
sha256_of <- function(f) {
  tool <- Sys.which(c("shasum", "sha256sum"))
  tool <- tool[nzchar(tool)]
  if (!length(tool)) return(NA_character_)
  a <- if (names(tool)[1] == "shasum") c("-a", "256", shQuote(f)) else shQuote(f)
  tolower(strsplit(system2(tool[[1]], a, stdout = TRUE)[1], "\\s+")[[1]][1])
}

# Checks downloaded LODES files against the checksums LEHD publishes.
verify_lodes <- function(files, section) {
  force(files)
  sums <- file.path(DEST, "lodes", "lodes_wa.sha256sum")
  if (!file.exists(sums)) return(invisible())
  ln <- readLines(sums, warn = FALSE)
  mm <- regmatches(ln, regexec("^([0-9a-fA-F]{64})\\s+\\*?(\\S+)", ln))
  mm <- mm[lengths(mm) == 3]
  if (!length(mm)) return(invisible())
  ref <- setNames(tolower(vapply(mm, `[`, "", 2)), basename(vapply(mm, `[`, "", 3)))
  for (f in files[file.exists(files) & basename(files) %in% names(ref)]) {
    got <- sha256_of(f)
    if (is.na(got)) return(invisible())             # no checksum tool on this machine
    ok <- identical(got, unname(ref[basename(f)]))
    cat(sprintf("  %-12s %s\n", if (ok) "sha256 ok" else "BAD SHA256", basename(f)))
    if (!ok) log_row(section, NA, f, "BAD CHECKSUM", "delete this file and re-run")
  }
  invisible()
}

lodes_get <- function(paths, notes, section) {
  files <- file.path(DEST, "lodes", basename(paths))
  for (i in seq_along(paths)) fetch(paste0(LODES, "/", paths[i]), files[i], section, note = notes[i])
  files
}

sec_lodes <- function() {
  y <- LODES_YEARS
  paths <- c(sprintf("wa/od/wa_od_main_JT00_%d.csv.gz", y),
             sprintf("wa/od/wa_od_main_JT01_%d.csv.gz", y),
             "wa/wa_xwalk.csv.gz", "wa/lodes_wa.sha256sum", "LODESTechDoc7.5.pdf")
  notes <- c(rep("home-to-work flows, all jobs (JT00)", length(y)),
             rep("home-to-work flows, primary jobs (JT01)", length(y)),
             "block-to-tract crosswalk", "checksums", "technical documentation")
  files <- lodes_get(paths, notes, "lodes")   # download first (version 2 skipped this step by mistake)
  verify_lodes(files, "lodes")
}

sec_lodes_ext <- function() {
  y <- LODES_YEARS
  paths <- c(sprintf("wa/wac/wa_wac_S000_JT00_%d.csv.gz", y),
             sprintf("wa/rac/wa_rac_S000_JT00_%d.csv.gz", y),
             "wa/lodes_wa.sha256sum")
  notes <- c(rep("jobs by workplace block: industry, race, ethnicity", length(y)),
             rep("jobs by residence block: industry, race, ethnicity", length(y)),
             "checksums")
  files <- lodes_get(paths, notes, "lodes_ext")
  verify_lodes(files, "lodes_ext")
}

# ---- GTFS in service during the study window (Transitland archive) -------------
GTFS_HELP <- c(
  "GTFS feeds in service Nov 2018 - Jan 2019 (King County Metro, Sound Transit, Washington State Ferries):",
  "  Transitland archives past versions of these feeds. Get an API key",
  "  (https://www.transit.land/documentation/rest-api/), add TRANSITLAND_API_KEY=... to ~/.Renviron,",
  "  and re-run with --only=gtfs. Any key can list versions; downloading an archived version needs a",
  "  plan that allows it (Transitland's docs list Professional and Enterprise; Transitland has also",
  "  offered a no-cost plan for non-commercial and academic use). If the download is refused, open the",
  "  version pages listed below and download those zips into the gtfs/ folder. All candidate versions",
  "  are listed in gtfs/transitland_feed_versions.csv.")

tl_url <- function(path, query = NULL) {
  q <- c(query, apikey = Sys.getenv("TRANSITLAND_API_KEY"))
  paste0("https://transit.land/api/v2/rest/", path, "?",
         paste0(names(q), "=", vapply(q, utils::URLencode, "", reserved = TRUE), collapse = "&"))
}

# Lists archived versions of one feed fetched between TL_FETCHED dates.
tl_versions <- function(feed) {
  rows <- list()
  after <- NULL
  for (page in 1:25) {
    q <- c(feed_onestop_id = feed, fetched_after = TL_FETCHED[["after"]],
           fetched_before = TL_FETCHED[["before"]], limit = "100",
           after = if (!is.null(after)) format(after, scientific = FALSE, trim = TRUE))
    res <- get_json(tl_url("feed_versions", q))
    if (is.null(res)) return(if (length(rows)) do.call(rbind, rows) else NULL)
    fv <- res$feed_versions
    if (is.null(fv) || !NROW(fv)) break
    rows[[length(rows) + 1]] <- data.frame(
      sha1       = fv$sha1,
      fetched_at = fv$fetched_at %||% NA_character_,
      earliest   = substr(fv$earliest_calendar_date %||% NA_character_, 1, 10),
      latest     = substr(fv$latest_calendar_date   %||% NA_character_, 1, 10),
      stringsAsFactors = FALSE)
    after <- res$meta$after
    if (is.null(after) || NROW(fv) < 100) break
  }
  if (length(rows)) do.call(rbind, rows) else data.frame()
}

# Ranks versions by days of the study window their service calendar covers,
# then by how close their fetch date is to the middle of the window.
rank_versions <- function(v) {
  e  <- as.Date(v$earliest)
  l  <- as.Date(v$latest)
  ov <- as.numeric(pmin(l, WINDOW[2]) - pmax(e, WINDOW[1])) + 1
  ov[is.na(ov) | ov < 0] <- 0
  v$overlap_days  <- ov
  v$days_from_mid <- abs(as.numeric(as.Date(substr(v$fetched_at, 1, 10)) - mean(WINDOW)))
  v[order(-v$overlap_days, v$days_from_mid), , drop = FALSE]
}

sec_gtfs <- function() {
  if (!nzchar(Sys.getenv("TRANSITLAND_API_KEY"))) {
    log_row("gtfs", NA, NA, "SKIPPED", "no TRANSITLAND_API_KEY; see MANUAL_DOWNLOADS.txt")
    MANUAL <<- c(MANUAL, GTFS_HELP)
    return(invisible())
  }
  found <- list()
  refused <- character(0)
  for (feed in names(TL_FEEDS)) {
    v <- tl_versions(feed)
    if (is.null(v)) {
      log_row("gtfs", NA, NA, "FAILED", paste(feed, "- could not list versions (check the API key)"))
      next
    }
    if (!nrow(v)) {
      log_row("gtfs", NA, NA, "NOT FOUND", paste(feed, "- no versions archived 2017-2019"))
      next
    }
    v <- rank_versions(v)
    v$feed <- feed
    found[[feed]] <- v
    best <- v[1, ]
    if (best$overlap_days == 0) {
      log_row("gtfs", NA, NA, "NOT FOUND", paste(feed, "- no archived version covers the window"))
      next
    }
    file <- file.path(DEST, "gtfs", sprintf("%s_%s_to_%s_%s.zip", feed, best$earliest, best$latest,
                                            substr(best$sha1, 1, 8)))
    ok <- fetch(tl_url(sprintf("feed_versions/%s/download", best$sha1)), file, "gtfs", big = TRUE,
                note = sprintf("%s; covers %d of %d window days", TL_FEEDS[[feed]],
                               as.integer(best$overlap_days), WINDOW_DAYS))
    if (!ok) refused <- c(refused, sprintf("  - https://www.transit.land/feeds/%s/versions/%s", feed, best$sha1))
  }
  if (length(found)) {
    out <- do.call(rbind, found)
    dir.create(file.path(DEST, "gtfs"), recursive = TRUE, showWarnings = FALSE)
    write.csv(out[c("feed", setdiff(names(out), "feed"))],
              file.path(DEST, "gtfs", "transitland_feed_versions.csv"), row.names = FALSE)
  }
  if (length(refused)) MANUAL <<- c(MANUAL, GTFS_HELP, refused)
  invisible()
}

# ---- extensions ------------------------------------------------------------------
sec_cenpop <- function()
  fetch("https://www2.census.gov/geo/docs/reference/cenpop2010/tract/CenPop2010_Mean_TR.txt",
        file.path(DEST, "cenpop", "CenPop2010_Mean_TR.txt"), "cenpop",
        note = "2010 tract centers of population, all US (keep STATEFP 53)")

sec_sld <- function()
  fetch("https://edg.epa.gov/EPADataCommons/public/OA/EPA_SmartLocationDatabase_V3_Jan_2021_Final.csv",
        file.path(DEST, "epa_sld", "EPA_SmartLocationDatabase_V3_Jan_2021_Final.csv"), "sld",
        note = "EPA Smart Location Database v3, all US block groups", big = TRUE)

sec_schools <- function() {
  url <- "https://nces.ed.gov/programs/edge/data/EDGE_GEOCODE_PUBLICSCH_1819.zip"
  zip <- file.path(DEST, "schools", basename(url))
  if (fetch(url, zip, "schools", note = "NCES EDGE public school locations, 2018-19"))
    utils::unzip(zip, exdir = file.path(DEST, "schools", "EDGE_GEOCODE_PUBLICSCH_1819"))
  fetch("https://data.wa.gov/api/views/u4gd-6wxx/rows.csv?accessType=DOWNLOAD",
        file.path(DEST, "schools", "OSPI_ReportCard_Enrollment_2018-19.csv"), "schools",
        note = "OSPI enrollment by school: race/ethnicity, English learners", big = TRUE)
  invisible()
}

sec_pums <- function() {
  base <- "https://www2.census.gov/programs-surveys/acs/data/pums/2019/5-Year/"
  fetch(paste0(base, "csv_pwa.zip"), file.path(DEST, "pums", "acs5_2019_csv_pwa.zip"), "pums",
        note = "ACS 2015-19 PUMS persons, WA (nativity, place-of-work PUMA)", big = TRUE)
  fetch(paste0(base, "csv_hwa.zip"), file.path(DEST, "pums", "acs5_2019_csv_hwa.zip"), "pums",
        note = "ACS 2015-19 PUMS housing units, WA", big = TRUE)
  invisible()
}

sec_xwalk <- function()
  fetch("https://www2.census.gov/geo/docs/maps-data/data/rel2020/tract/tab20_tract20_tract10_st53.txt",
        file.path(DEST, "crosswalks", "tab20_tract20_tract10_st53.txt"), "xwalk",
        note = "2020-to-2010 tract relationship file, WA")

sec_osm <- function() {
  base <- "https://download.geofabrik.de/north-america/us/"
  ok <- fetch(paste0(base, "washington-190101.osm.pbf"), file.path(DEST, "osm", "washington-190101.osm.pbf"),
              "osm", note = "OpenStreetMap WA, 1 Jan 2019 snapshot", big = TRUE, log_fail = FALSE)
  if (!ok)
    fetch(paste0(base, "washington-latest.osm.pbf"), file.path(DEST, "osm", "washington-latest.osm.pbf"),
          "osm", note = "CURRENT OpenStreetMap, not 2019 (the 2019 snapshot was unavailable)", big = TRUE)
  invisible()
}

sec_socialcap <- function() {
  hdx <- "https://data.humdata.org/dataset/85ee8e10-0c66-4635-b997-79b6fad44c71/resource/"
  fetch(paste0(hdx, "ab878625-279b-4bef-a2b3-c132168d536e/download/social_capital_zip.csv"),
        file.path(DEST, "social_capital", "social_capital_zip.csv"), "socialcap",
        note = "Social Capital Atlas, ZIP level")
  fetch(paste0(hdx, "fbe5b0b9-e81c-41c7-a9f2-3ebf8212cf64/download/data_release_readme_31_07_2022_nomatrix.pdf"),
        file.path(DEST, "social_capital", "social_capital_README.pdf"), "socialcap", note = "README")
  invisible()
}

MANUAL_STATIC <- c(
  "Data this script can't download (licensed, or behind a sign-in)",
  "================================================================",
  "- SafeGraph pings (Oct 31 2018 - Jan 31 2019) and the device-to-home-block-group file: you have these.",
  "- SafeGraph Places and Geometry, Advan Neighborhood Patterns, Veraset Movement: through Dewey",
  "  (https://www.deweydata.io), under your institution's subscription.",
  "- PSRC Household Travel Survey, 2017 and 2019 waves: NREL Transportation Secure Data Center",
  "  (https://www.nrel.gov/transportation/secure-transportation-data/) or PSRC directly.",
  "- CTPP tract-to-tract worker flows (2012-16 or 2017-21): AASHTO's CTPP portal",
  "  (https://ctppdata.transportation.org) or PSRC's R package psrcctpp (https://psrc.github.io/psrcctpp/).",
  "- Meta Social Connectedness Index: https://data.humdata.org/dataset/social-connectedness-index",
  "  (check which US geographies the January 2026 release covers).")

# ---- run -----------------------------------------------------------------------
SECTIONS <- list(
  acs       = function() acs_section(ACS_REPL, "acs"),
  tiger     = sec_tiger,
  lodes     = sec_lodes,
  gtfs      = sec_gtfs,
  acs_ext   = function() acs_section(ACS_EXT, "acs_ext"),
  lodes_ext = sec_lodes_ext,
  cenpop    = sec_cenpop,
  sld       = sec_sld,
  schools   = sec_schools,
  pums      = sec_pums,
  xwalk     = sec_xwalk,
  osm       = sec_osm,
  socialcap = sec_socialcap)

cat("Destination:", DEST, "\nSections:   ", paste(RUN, collapse = ", "), "\n")
cat("Census key:", if (nzchar(Sys.getenv("CENSUS_API_KEY"))) "found" else "none (fine)",
    "| Transitland key:", if (nzchar(Sys.getenv("TRANSITLAND_API_KEY"))) "found" else "none",
    "| system curl:", if (HAVE_CURL) "found" else "not found", "\n\n")

check_connections(unique(unname(SECTION_HOSTS[intersect(RUN, names(SECTION_HOSTS))])))

for (s in RUN) {
  cat(sprintf("\n== %s ==\n", s))
  tryCatch(SECTIONS[[s]](), error = function(e) log_row(s, NA, NA, "ERROR", conditionMessage(e)))
}

# Manifest: keep rows from earlier runs for sections not re-run this time.
mf  <- file.path(DEST, "manifest.csv")
new <- if (length(MANIFEST)) do.call(rbind, MANIFEST) else NULL
if (!is.null(new)) new[] <- lapply(new, as.character)
old <- if (file.exists(mf)) tryCatch(read.csv(mf, colClasses = "character"), error = function(e) NULL) else NULL
if (!is.null(old) && !is.null(new) && identical(names(old), names(new)))
  new <- rbind(old[!old$section %in% RUN, , drop = FALSE], new)
if (!is.null(new)) write.csv(new, mf, row.names = FALSE, na = "")

writeLines(c(MANUAL_STATIC, if (length(MANUAL)) c("", "From this run:", MANUAL)),
           file.path(DEST, "MANUAL_DOWNLOADS.txt"))

# Failed files, with where each one belongs, for downloading in a browser instead.
failed <- Filter(function(r) r$status == "FAILED" && r$section != "gtfs" && !is.na(r$url) && !is.na(r$file),
                 MANIFEST)
ff <- file.path(DEST, "FAILED_DOWNLOADS.txt")
if (length(failed)) {
  writeLines(c("These downloads failed. You can open each URL in a browser and save the file at the path shown.",
               "(The Census API links return JSON: save the page as the .json file named.)", "",
               vapply(failed, function(r) paste0(r$url, "\n  -> ", file.path(DEST, r$file)), "")), ff)
} else if (file.exists(ff)) unlink(ff)

st <- vapply(MANIFEST, function(r) r$status, "")
problems <- sum(st %in% c("FAILED", "ERROR", "BAD CHECKSUM", "PARSE FAILED"))
cat(sprintf("\nDone: %d files in place, %d problems, %d skipped or not found.\n",
            sum(st %in% c("downloaded", "present")), problems, sum(st %in% c("SKIPPED", "NOT FOUND"))))
cat("Manifest:            ", mf, "\nStill to get by hand: ", file.path(DEST, "MANUAL_DOWNLOADS.txt"), "\n", sep = "")
if (length(failed)) {
  cat("Failed downloads are listed in ", ff, ". Re-running skips files already downloaded.\n", sep = "")
} else if (problems) {
  cat("See the rows marked FAILED, ERROR or BAD CHECKSUM in manifest.csv.\n")
}
if (any(st == "SKIPPED")) cat("Skipped sections need an API key; MANUAL_DOWNLOADS.txt says how to get one.\n")
