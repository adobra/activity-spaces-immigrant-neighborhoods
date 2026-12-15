#!/bin/bash
# run_review7.sh - runs the R scripts of review 7 (optional analyses F1 to F11), one log file per script.
#
# Usage, from a terminal:
#   bash code/review7/run_review7.sh STEP        # from the repository folder, with PROJECT_DIR set (see the README)
# STEP is one of
#   checks    short test runs, side by side (about 3 minutes)
#   quick     coverage (F7), co-national isolation (F10), scale (F8), activity spaces (F6), side by side (about 5 minutes)
#   boot      spatial bootstraps for home checks (F3) and tract types (F4)          (about 45 minutes with 30 workers)
#   network   race-adjusted row-rank fit (F2) and the four CAR-prior fits (F11)     (5 processes, about 30 to 60 minutes)
#   roads     road distances and their bootstrap (F1)                              (about 1 hour)
#   periods   periods without the holiday weeks (F5): ping files, combine, bootstrap (about 30 minutes)
#   all       everything after the checks, with at most 30 R processes at a time (about 2 to 2.5 hours):
#             the network fits and the road distances run in the background while quick, boot, roads, and periods run
#             in turn with the remaining 24 workers
# Optional settings: R7_WORKERS (default 30, the number of R processes the computer can run at once) and R7_B (default
# 1000 bootstrap replicates), e.g. R7_WORKERS=20 bash ".../run_review7.sh" boot
# Logs: Analysis/sensitivity/review7/logs/<script step>.log. Results: Analysis/sensitivity/review7/*.csv (aggregates).

set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"                 # the folder of the R scripts
PROJECT="${R7_PROJECT:-${PROJECT_DIR:-$PWD}}"
cd "$PROJECT" || { echo "Project folder not found: $PROJECT"; exit 1; }
LOG="Analysis/sensitivity/review7/logs"
mkdir -p "$LOG"
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
WORKERS="${R7_WORKERS:-30}"
B="${R7_B:-1000}"
ROADS="Analysis/sensitivity/review7/inputs/road_dist_397.csv.gz"

run() {   # run LOGNAME SCRIPT [ARGS...]: one R script, its output in LOGNAME.log
  local name="$1" script="$2"; shift 2
  echo "== $name: started $(date '+%H:%M')"
  if Rscript "$HERE/$script" "$@" > "$LOG/$name.log" 2>&1; then
    echo "   $name: finished $(date '+%H:%M')"
  else
    echo "   $name: FAILED $(date '+%H:%M'); last lines of $LOG/$name.log:"
    tail -n 15 "$LOG/$name.log"
    return 1
  fi
}
together() {   # run the given commands side by side; fails if any of them fails
  local pids=() s=0
  for c in "$@"; do eval "$c" & pids+=($!); done
  for p in "${pids[@]}"; do wait "$p" || s=1; done
  return $s
}

step_checks() {
  together "run coverage_check review7_coverage.R check" "run homes_check review7_homes.R check" \
           "run types_check review7_types.R check" "run car_check review7_car.R check"
}
step_quick() {
  together "run coverage review7_coverage.R run $B 4" "run conational review7_conational.R run" \
           "run scale review7_scale.R run" "run activity review7_activity.R run"
}
step_boot() {
  run homes review7_homes.R run "$B" "$WORKERS" &&
  run types review7_types.R run "$B" "$WORKERS"
}
step_network() {
  together "run network_fit review7_network.R fit && run network_summary review7_network.R summary" \
           "run car_fit review7_car.R fit all 4 && run car_summary review7_car.R summary"
}
step_distances() {
  if [ -f "$ROADS" ]; then echo "== roads_distances: already done ($ROADS)"; return 0; fi
  run roads_distances review7_roads.R distances
}
step_roads() {
  step_distances &&
  run roads_check review7_roads.R check &&
  run roads       review7_roads.R run "$B" "$WORKERS"
}
step_periods() {
  run periods_check1  review7_periods.R check1 &&
  run periods_shards  review7_periods.R shards "$WORKERS" &&
  run periods_combine review7_periods.R combine &&
  run periods_check   review7_periods.R check &&
  run periods         review7_periods.R run "$B" "$WORKERS"
}
step_all() {
  # background: 5 processes for the network fits and 1 for the road distances; foreground: the rest of the budget
  step_network & local p_net=$!
  step_distances & local p_dist=$!
  local total=$WORKERS
  WORKERS=$(( total > 12 ? total - 6 : 6 ))
  local s=0
  step_quick && step_boot || s=1
  if [ $s -eq 0 ]; then
    wait $p_dist || s=1
    [ $s -eq 0 ] && { step_roads && step_periods || s=1; }
  fi
  wait $p_net || s=1
  wait $p_dist 2>/dev/null
  return $s
}

case "${1:-}" in
  checks)  step_checks ;;
  quick)   step_quick ;;
  boot)    step_boot ;;
  network) step_network ;;
  roads)   step_roads ;;
  periods) step_periods ;;
  all)     step_all ;;
  *) echo "Usage: bash run_review7.sh {checks|quick|boot|network|roads|periods|all}"; exit 1 ;;
esac
status=$?
if [ $status -eq 0 ]; then echo "== ${1}: all done $(date '+%Y-%m-%d %H:%M')"; else echo "== ${1}: stopped after a failure (see above)"; fi
exit $status
