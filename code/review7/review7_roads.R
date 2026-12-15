# review7_roads.R  (review 7, F1)
# Distances along the road network in place of straight-line distances, in the fitted benchmarks and in the gravity
# models of the flows. The paper corrects straight-line distances only for the two largest barriers (distances between
# centers of population with indicators for Lake Washington and the Vashon ferry, S2 Table J).
#
# Step 1, "distances": shortest road distances between the 2010 centers of population of the 397 tracts, from the
#   OpenStreetMap extract of Washington of 1 January 2019 (Geofabrik, washington-190101.osm.pbf, saved as
#   Data/osm/washington-190101.osm.pbf or at the path in the environment variable R7_OSM), with the dodgr package
#   and the motorcar weighting profile (roads open to cars, from motorways to residential and service roads). Vashon and
#   Maury Islands have no road link to the mainland, so trips between them and the mainland add the crossing between the
#   Vashon and Fauntleroy ferry terminals (straight line) to the road distances to the two terminals. The result, a
#   tract-pair table that holds no SafeGraph data, goes to Analysis/sensitivity/review7/inputs/road_dist_397.csv.gz.
# Step 2, "check" or "run": with these distances, the gravity, gravity-with-ferry, and margin-preserving benchmarks
#   (refitted, natural cubic spline in log road distance with 4 degrees of freedom), their excess and departures, and the
#   log odds ratios of the gravity models with distance and with distance and commuting; spatial-bootstrap 95% intervals
#   as in S2 Table H. The same replicates give the straight-line and population-center versions for comparison.
#
# Run from a terminal:
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   Rscript code/review7/review7_roads.R distances            # 10 to 30 minutes; memory 4 to 8 GB
#   Rscript code/review7/review7_roads.R check                # a few minutes
#   Rscript code/review7/review7_roads.R run 1000 30          # about 25 to 35 minutes with 30 workers
# Needs: install.packages(c("sf", "dodgr", "fixest"))
# Outputs: Analysis/sensitivity/review7/inputs/road_dist_397.csv.gz, roads_distance_info.txt, roads_summary.csv,
#          roads_reps_K40.csv (and K20, K80)

here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else
    file.path(getwd(), "code", "review7")        # when sourced from the repository folder
}
source(file.path(here(), "review7_common.R"))
ra <- run_args(1000L, 20L)
INP7 <- file.path(R7$out, "inputs")
dir.create(INP7, showWarnings = FALSE)
road_file <- file.path(INP7, "road_dist_397.csv.gz")
hav <- function(lon1, lat1, lon2, lat2) {                 # great-circle distance in km
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371.0088 * asin(sqrt(pmin(a, 1)))
}

if (ra$mode == "distances") {
  need(c("sf", "dodgr"))
  pbf <- Sys.getenv("R7_OSM", file.path(R7$project, "Data", "osm", "washington-190101.osm.pbf"))
  if (!file.exists(pbf)) stop("Download the OpenStreetMap extract first (see README_review7.md): ", pbf, call. = FALSE)
  bb <- c(min(trk$pc_lon) - 0.2, min(trk$pc_lat) - 0.15, max(trk$pc_lon) + 0.2, max(trk$pc_lat) + 0.15)
  wkt <- sprintf("POLYGON((%.6f %.6f, %.6f %.6f, %.6f %.6f, %.6f %.6f, %.6f %.6f))",
                 bb[1], bb[2], bb[3], bb[2], bb[3], bb[4], bb[1], bb[4], bb[1], bb[2])
  HW <- c("motorway", "motorway_link", "trunk", "trunk_link", "primary", "primary_link", "secondary", "secondary_link",
          "tertiary", "tertiary_link", "unclassified", "residential", "living_street", "service")
  q <- sprintf("SELECT osm_id, highway FROM lines WHERE highway IN (%s)", paste0("'", HW, "'", collapse = ", "))
  say("Reading roads from %s, started %s", pbf, format(Sys.time(), "%H:%M"))
  L <- sf::st_read(pbf, query = q, wkt_filter = wkt, quiet = TRUE)          # the query names the layer
  L <- L[!sf::st_is_empty(L), ]
  L <- suppressWarnings(sf::st_cast(L, "LINESTRING"))
  L <- sf::st_sf(osm_id = as.character(L$osm_id), highway = L$highway, geometry = sf::st_geometry(L))
  say("%d road segments; building the graph", nrow(L))
  graph <- dodgr::weight_streetnet(L, wt_profile = "motorcar", type_col = "highway", id_col = "osm_id")
  if (!"component" %in% names(graph)) graph <- dodgr::dodgr_components(graph)
  big <- as.integer(names(which(table(graph$component) >= 500)))
  graph <- graph[graph$component %in% big, ]
  say("Graph: %d edges in %d components with at least 500 edges", nrow(graph), length(big))
  pts <- cbind(x = trk$pc_lon, y = trk$pc_lat)
  dm <- dodgr::dodgr_dists(graph, from = pts, to = pts) / 1000                     # km
  term <- rbind(vashon = c(x = -122.4637, y = 47.5106), fauntleroy = c(x = -122.3967, y = 47.5231))
  dt <- dodgr::dodgr_dists(graph, from = pts, to = term) / 1000
  ferry_km <- hav(term[1, 1], term[1, 2], term[2, 1], term[2, 2])
  island <- is.finite(dt[, 1]) & !is.finite(dt[, 2])
  say("Tracts on Vashon and Maury Islands: %d; ferry crossing %.1f km", sum(island), ferry_km)
  for (i in which(island)) for (j in which(!island)) {
    dm[i, j] <- dt[i, 1] + ferry_km + dt[j, 2]
    dm[j, i] <- dt[j, 2] + ferry_km + dt[i, 1]
  }
  oneway <- !is.finite(dm) & is.finite(t(dm))            # a center reached only against a one-way street
  dm[oneway] <- t(dm)[oneway]
  diag(dm) <- 0
  bad <- sum(!is.finite(dm[offd]))
  if (bad) stop(bad, " pairs have no road distance: check the matching of the centers of population to the roads.", call. = FALSE)
  dm <- pmax(dm, 0.1)
  out <- data.frame(home_tract10 = ids[all_pairs[, 1]], dest_tract10 = ids[all_pairs[, 2]], road_km = dm[all_pairs])
  con <- gzfile(road_file, "w"); write.csv(out, con, row.names = FALSE); close(con)
  ratio <- dm[offd] / pmax(DISTPC[offd], 0.1)
  info <- c(sprintf("Road distances written %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
            sprintf("%s; sf %s; dodgr %s", R.version.string, as.character(utils::packageVersion("sf")),
                    as.character(utils::packageVersion("dodgr"))),
            sprintf("pairs with the distance of the reverse direction (one-way streets): %d", sum(oneway)),
            sprintf("road segments %d, graph edges %d", nrow(L), nrow(graph)),
            sprintf("island tracts %d, ferry crossing %.2f km", sum(island), ferry_km),
            sprintf("road distance / distance between centers of population: median %.2f, 10th percentile %.2f, 90th %.2f",
                    median(ratio), quantile(ratio, 0.1), quantile(ratio, 0.9)),
            sprintf("pairs crossing Lake Washington: median ratio %.2f", median(ratio[MATS$LAKE[offd] == 1])))
  writeLines(info, file.path(R7$out, "roads_distance_info.txt"))
  say("%s", paste(info, collapse = "\n"))
  quit(save = "no")
}

# ---- step 2: benchmarks and gravity models with road distances ------------------------------------------------------
need(c("splines", "parallel", "fixest"))
suppressPackageStartupMessages(library(fixest))
setFixest_nthreads(1)
if (!file.exists(road_file)) stop("Run the 'distances' step first.", call. = FALSE)
rd <- read.csv(gzfile(road_file), colClasses = c(home_tract10 = "character", dest_tract10 = "character"))
kr <- cbind(match(rd$home_tract10, ids), match(rd$dest_tract10, ids))
ROAD <- matrix(0, n, n); ROAD[kr] <- rd$road_km
stopifnot(all(ROAD[offd] > 0))
NSrd <- add_spline(ROAD, offd, "NSRD")
th <- read_theta(R7$theta, ids)
MATS$Y_SG <- rowshares(th)
MATS$A_SG <- away_shares(MATS$Y_SG)
o_sg <- as.vector(MATS$A_SG %*% pi_)
MR <- rowSums(MATS$Y_SG * offd); MC <- colSums(MATS$Y_SG * offd)
FLOW <- list(b = c(INTER, NSg), c = c(INTER, NSg, "COMM"), b_pclf = c(INTER, NSpc, "LAKE", "FERRY"),
             b_rd = c(INTER, NSrd), c_rd = c(INTER, NSrd, "COMM"), b_rdf = c(INTER, NSrd, "FERRY"),
             c_rdf = c(INTER, NSrd, "FERRY", "COMM"))
BENCH <- list(grav = c(NSg, "LPOP", "LJOBS"), pclf = c(NSpc, "LPOP", "LJOBS", "LAKE", "FERRY"),
              rd = c(NSrd, "LPOP", "LJOBS"), rdf = c(NSrd, "LPOP", "LJOBS", "FERRY"))
MP <- list(mp = list(NSg, character(0)), mppclf = list(NSpc, c("LAKE", "FERRY")), mprd = list(NSrd, character(0)),
           mprdf = list(NSrd, "FERRY"))
COLS <- unique(c("Y_SG", "A_SG", unlist(FLOW), unlist(BENCH)))
east <- trk$eastside == 1
stats_fun <- function(idx, ab) {
  df <- pairs_df(ab, idx, COLS)
  res <- c()
  for (s in names(FLOW)) {
    b <- safe_ppml(df, "Y_SG", FLOW[[s]], "fo + fd")
    if (!is.null(b)) res <- c(res, psis(b, paste0("sg_", s, "_")))
  }
  tE <- typ[idx]; qv <- trk$income_q[idx]
  BEN <- list()
  for (s in names(BENCH)) {
    b <- fit_for_prediction(df, "A_SG", BENCH[[s]], "fo", paste0("bench_", s))
    if (!is.null(b)) BEN[[s]] <- predict_shares(b, BENCH[[s]])
  }
  for (s in names(MP)) {
    W <- margin_preserving(df, "Y_SG", MP[[s]][[1]], MP[[s]][[2]], MR, MC, paste0("mp_", s))
    if (!is.null(W)) BEN[[s]] <- W
  }
  res["gap_obs"] <- gap(o_sg, idx)
  for (s in names(BEN)) {
    Eb <- as.vector(BEN[[s]] %*% pi_)
    dep <- 100 * (o_sg - Eb)
    res[paste0("gap_", s)] <- gap(Eb, idx)
    res[paste0("excess_", s)] <- res[["gap_obs"]] - res[[paste0("gap_", s)]]
    for (g in c("E", "N")) res[sprintf("dep_%s_%s", s, g)] <- mean_if(dep[idx], tE == g)
    res[paste0("dep_", s, "_E_Q4")] <- mean_if(dep[idx], tE == "E" & qv == "Q4")
    res[paste0("dep_", s, "_E_east")] <- mean_if(dep[idx], tE == "E" & east[idx])
  }
  res
}
t0 <- Sys.time()
STORE <- TRUE
full <- stats_fun(seq_len(n), all_pairs)
STORE <- FALSE
say("Full data: %d statistics in %.0f seconds", length(full), as.numeric(difftime(Sys.time(), t0, units = "secs")))
show <- c("gap_obs", "excess_grav", "excess_pclf", "excess_rd", "excess_rdf", "excess_mp", "excess_mppclf", "excess_mprd",
          "excess_mprdf", "sg_b_psi_EN", "sg_b_pclf_psi_EN", "sg_b_rd_psi_EN", "sg_c_rd_psi_EN", "dep_grav_N", "dep_rd_N",
          "dep_grav_E_Q4", "dep_rd_E_Q4", "dep_mprd_E_Q4")
print(round(full[intersect(show, names(full))], 3))
say("Published: gap 1.86; excess 0.45 (gravity), 0.31 (centers of population, lake, ferry), 0.48 (margin-preserving),
0.36 (margin-preserving with centers of population, lake, ferry); psi_EN 0.48 (b), 0.39 (b with centers, lake, ferry).")
S <- spatial_bootstrap(stats_fun, full, boot_runs(ra$mode, ra$B), if (ra$mode == "check") 1L else ra$workers,
                       tag = "roads", save_reps = ra$mode == "run")
if (ra$mode == "run") {
  write.csv(S, file.path(R7$out, "roads_summary.csv"), row.names = FALSE)
  say("Wrote %s", file.path(R7$out, "roads_summary.csv"))
} else {
  print(S[S$statistic %in% show, ], digits = 3)
  say("Check finished. If both test replicates have all statistics, start the full run.")
}
