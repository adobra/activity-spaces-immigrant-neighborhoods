# prepare_dewey_data.R
# Turns the two Dewey downloads into files sized for the King County analysis:
#   1. Washington rows of Advan Neighborhood Patterns Plus, 2019, one Parquet file per month
#      (the download covers the whole US, about 110 GB).
#   2. King County home-to-destination counts on the paper's 2010 census tracts.
#   3. SafeGraph Places counts per 2010 King County tract.
# Run it from RStudio (Source). It needs the arrow, dplyr and jsonlite packages. Step 1 reads all of the
# Neighborhood Patterns files once and takes a while; re-running skips months already extracted.
#
# Matching assumptions (approximate matching, agreed for this project):
#   * Neighborhood Patterns codes areas as 2020 block groups. Each 2020 tract is assigned to the 2010 tract
#     that holds the largest share of its land (Census 2020-to-2010 tract relationship file). In King County,
#     482 of the 494 2020 tracts with land lie at least 95% inside one 2010 tract, the least is 78% inside,
#     and all 397 populated 2010 tracts receive at least one 2020 tract.
#   * Temporal stability: the 2019 Neighborhood Patterns months and the current (2026) Places release stand
#     in for the study window, Oct 31, 2018 to Jan 31, 2019. Only January 2019 overlaps the window.
#     Places dated as opened after the window or closed before it are left out of the window counts, but
#     most places have no opening date, so that filter is partial.
#   * Places were assigned to 2010 tracts by point-in-polygon against the TIGER 2019 tract file when the
#     download was checked (places_us_wa_tract2010.csv).
#
# About the home-area counts: Neighborhood Patterns+ scales the panel's device counts up to estimates for
# the adult population (Advan's data dictionary), so the "visitors" columns below are estimates, not raw
# device counts. In the 2019 rows checked they are whole multiples of a monthly factor of roughly 8.5 to 9.3.
# That doesn't matter for shares or weights. Each destination's own block group is included as a home area,
# and homes outside Washington (including Canadian areas, "CA:...") are kept but get no tract.
#
# Licensed Dewey data, and everything derived from them, stay outside Dropbox (out_dir below). The public
# tract crosswalk built here is saved next to the Census file in Data/crosswalks.

CONFIG <- list(
  np_dir    = "~/safegraph2_data/dewey/neighborhood_patterns_plus_wa_2019/dewey-downloads/wa-2019-neightborhood-patterns",
  places_tr = "~/safegraph2_data/dewey/safegraph_global_places/places_us_wa_tract2010.csv",
  crosswalk = "Data/crosswalks/tab20_tract20_tract10_st53.txt",
  out_dir   = "~/safegraph2_data/dewey/derived",
  county    = "53033",              # King County, WA
  home_col  = "DEVICE_HOME_AREAS",  # or WEEKDAY_DEVICE_HOME_AREAS, WEEKEND_DEVICE_HOME_AREAS, ...
  window    = c("2018-10-31", "2019-01-31"),
  overwrite = FALSE                 # TRUE re-extracts months already done in step 1
)

# ---- Setup ---------------------------------------------------------------------------------
need <- c("arrow", "dplyr", "jsonlite")
missing_pkgs <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install these packages first, then run again: install.packages(c(",
       paste0('"', missing_pkgs, '"', collapse = ", "), "))", call. = FALSE)
}
suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
})
say <- function(fmt, ...) message(sprintf(fmt, ...))

P <- lapply(CONFIG[c("np_dir", "places_tr", "crosswalk", "out_dir")], path.expand)
if (grepl("dropbox", tolower(P$out_dir))) {
  stop("out_dir is inside Dropbox. Licensed Dewey data must stay outside Dropbox.", call. = FALSE)
}
for (f in c(P$np_dir, P$places_tr, P$crosswalk)) {
  if (!file.exists(f)) stop("Not found: ", f, call. = FALSE)
}
dir.create(P$out_dir, recursive = TRUE, showWarnings = FALSE)

np_files <- list.files(P$np_dir, pattern = "\\.parquet$", full.names = TRUE)
if (!length(np_files)) stop("No Parquet files in ", P$np_dir, call. = FALSE)
if (!CONFIG$home_col %in% names(open_dataset(np_files[1], format = "parquet"))) {
  stop("Column ", CONFIG$home_col, " is not in the Neighborhood Patterns files.", call. = FALSE)
}
months <- sort(unique(substr(basename(np_files), 1, 7)))   # file names start with YYYY-MM-01--

# ---- 1. Washington rows of Neighborhood Patterns Plus, one file per month --------------------
wa_dir <- file.path(P$out_dir, "np_plus_wa_2019")
dir.create(wa_dir, showWarnings = FALSE)
say("Step 1: Washington rows from %d Neighborhood Patterns files, %s to %s",
    length(np_files), months[1], months[length(months)])
for (m in months) {
  dest <- file.path(wa_dir, paste0(m, ".parquet"))
  if (file.exists(dest) && !CONFIG$overwrite) {
    say("  %s: already extracted", m)
    next
  }
  t0 <- Sys.time()
  tab <- open_dataset(np_files[startsWith(basename(np_files), m)], format = "parquet") |>
    filter(REGION == "WA") |>
    compute()
  tmp <- paste0(dest, ".part")
  write_parquet(tab, tmp)
  file.rename(tmp, dest)
  say("  %s: %d Washington block groups (%.0f s)", m, tab$num_rows,
      as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# ---- 2. 2020-to-2010 tract crosswalk: largest shared land area --------------------------------
xw <- read.delim(P$crosswalk, sep = "|", colClasses = "character", fileEncoding = "UTF-8-BOM")
for (v in c("AREALAND_PART", "AREAWATER_PART", "AREALAND_TRACT_20")) xw[[v]] <- as.numeric(xw[[v]])
xw <- xw[order(xw$GEOID_TRACT_20, -xw$AREALAND_PART, -xw$AREAWATER_PART), ]
best <- xw[!duplicated(xw$GEOID_TRACT_20), ]
best <- data.frame(
  tract20       = best$GEOID_TRACT_20,
  tract10       = best$GEOID_TRACT_10,
  share_of_land = ifelse(best$AREALAND_TRACT_20 > 0,
                         round(best$AREALAND_PART / best$AREALAND_TRACT_20, 4), NA)
)
write.csv(best, file.path(dirname(P$crosswalk), "tract20_to_tract10_wa_largest_overlap.csv"), row.names = FALSE)
to10 <- setNames(best$tract10, best$tract20)
kc20 <- startsWith(best$tract20, CONFIG$county)
say("Step 2: %d King County 2020 tracts matched to %d 2010 tracts; %d lie at least 95%% inside theirs",
    sum(kc20), length(unique(best$tract10[kc20])), sum(best$share_of_land[kc20] >= 0.95, na.rm = TRUE))

# ---- 3. King County home-to-destination counts -------------------------------------------------
parse_counts <- function(json) {   # '{"530330001001":12,...}' -> named numeric vector
  if (is.na(json) || !nzchar(json) || json == "{}") return(numeric(0))
  unlist(jsonlite::fromJSON(json))
}
say("Step 3: King County destinations, home areas from %s", CONFIG$home_col)
od_list <- list()
for (m in months) {
  wa <- read_parquet(file.path(wa_dir, paste0(m, ".parquet")),
                     col_select = all_of(c("AREA", CONFIG$home_col)))
  wa <- wa[startsWith(wa$AREA, CONFIG$county), ]
  vals <- lapply(wa[[CONFIG$home_col]], parse_counts)
  v <- unlist(unname(vals))
  if (!length(v)) {
    say("  %s: no home areas listed", m)
    next
  }
  od_list[[m]] <- data.frame(month = m, dest_cbg = rep(wa$AREA, lengths(vals)), home_cbg = names(v),
                             visitors = unname(v), stringsAsFactors = FALSE)
  say("  %s: %d King County block groups, %d block-group pairs", m, nrow(wa), length(v))
}
od <- bind_rows(od_list)
od$dest_tract10 <- unname(to10[substr(od$dest_cbg, 1, 11)])
od$home_tract10 <- unname(to10[substr(od$home_cbg, 1, 11)])   # NA when the home is outside Washington
od$home_where <- ifelse(is.na(od$home_tract10), "outside WA",
                        ifelse(startsWith(od$home_tract10, CONFIG$county), "King County", "rest of WA"))
write_parquet(od, file.path(P$out_dir, "np_kc_destinations_home_cbg_2019.parquet"))
say("  destination block groups matched to a 2010 tract: %.1f%%", 100 * mean(!is.na(od$dest_tract10)))
shares <- tapply(od$visitors, od$home_where, sum) / sum(od$visitors)
say("  counts by home location: %s", paste(sprintf("%s %.1f%%", names(shares), 100 * shares), collapse = ", "))

kc_od <- od |>
  filter(!is.na(dest_tract10), home_where == "King County") |>
  group_by(month, home_tract10, dest_tract10) |>
  summarise(visitors = sum(visitors), .groups = "drop")
write.csv(kc_od, file.path(P$out_dir, "np_kc_od_tract2010_2019_by_month.csv"), row.names = FALSE)
kc_total <- kc_od |>
  group_by(home_tract10, dest_tract10) |>
  summarise(visitors = sum(visitors), .groups = "drop")
write.csv(kc_total, file.path(P$out_dir, "np_kc_od_tract2010_2019_total.csv"), row.names = FALSE)
say("  %d home tracts x %d destination tracts, %d tract pairs with visits in 2019",
    n_distinct(kc_total$home_tract10), n_distinct(kc_total$dest_tract10), nrow(kc_total))

# ---- 4. SafeGraph Places per 2010 King County tract ---------------------------------------------
pl <- read.csv(P$places_tr, colClasses = "character", na.strings = "")
pl <- pl[pl$IN_KING_COUNTY == "TRUE", ]
pl$in_window <- (is.na(pl$OPENED_ON) | pl$OPENED_ON <= CONFIG$window[2]) &
                (is.na(pl$CLOSED_ON) | pl$CLOSED_ON >= CONFIG$window[1])
tracts <- sort(unique(pl$TRACT_GEOID10))
counts <- data.frame(
  tract10          = tracts,
  places_all       = as.integer(table(pl$TRACT_GEOID10)[tracts]),
  places_in_window = as.integer(table(factor(pl$TRACT_GEOID10[pl$in_window], levels = tracts)))
)
write.csv(counts, file.path(P$out_dir, "places_kc_tract2010_counts.csv"), row.names = FALSE)
pl$TOP_CATEGORY[is.na(pl$TOP_CATEGORY)] <- "(no category)"
by_cat <- pl[pl$in_window, ] |>
  count(tract10 = TRACT_GEOID10, top_category = TOP_CATEGORY, name = "places")
write.csv(by_cat, file.path(P$out_dir, "places_kc_tract2010_by_category.csv"), row.names = FALSE)
say("Step 4: %d King County places in %d tracts, %d counted as present in the study window",
    nrow(pl), length(tracts), sum(pl$in_window))

say("Done. Files are in %s:", P$out_dir)
for (f in c("np_plus_wa_2019/ (one Parquet file per month)", "np_kc_destinations_home_cbg_2019.parquet",
            "np_kc_od_tract2010_2019_by_month.csv", "np_kc_od_tract2010_2019_total.csv",
            "places_kc_tract2010_counts.csv", "places_kc_tract2010_by_category.csv")) {
  say("  %s", f)
}
