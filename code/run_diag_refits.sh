#!/bin/bash
# run_diag_refits.sh
# Refits every tobit network regression of the paper and of S1 and S2 Appendices with the diagonal of the latent matrix
# redrawn at every iteration (AME_DIAG=1; code/review5/review5_diag_refit.R explains and tests the change), then writes
# the summaries. 135 fits:
#   code/ame_models.R                    models 1-6 (model 5 is the unadjusted model, model 6 the adjusted model)
#   code/ame_models_rev12.R              m7-m10 (m10 is the race-adjusted model), three more chains of models 5 and 6
#   code/review5/review5_network_more.R  three more chains of m7, m8, and m9, and the population-center distances
#   code/review5/review5_network.R       three more chains of the race-adjusted model, typ_6, the sensitivity fits
#                                        (floors, gap thresholds, priors, spline, differences, multiplicative effects),
#                                        and the 80 fits of the delete-one-cluster jackknife
# The two fits with the row-rank likelihood are not repeated: that likelihood redraws the diagonal already.
# Fits go to ~/safegraph2_data/derived/diag/ and summaries to Analysis/diag/; the earlier fits and summaries are not
# changed. Fits that exist are skipped, so the command can be repeated after an interruption.
#
# Run from a terminal (caffeinate keeps the Mac awake; the terminal window must stay open):
#   cd <repository folder>        # with PROJECT_DIR and SAFEGRAPH_DIR set (see the README)
#   caffeinate -i bash code/run_diag_refits.sh 18
# The number is how many fits run at once (default 18). To change it while the script runs, write the new number to
# ~/safegraph2_data/derived/diag/logs/workers, for example:  echo 24 > ~/safegraph2_data/derived/diag/logs/workers
# Each fit takes about 50 to 80 minutes when many run at once: about 6 to 8 hours in all. Ctrl-C stops every fit.
# One log per fit in ~/safegraph2_data/derived/diag/logs/.

set -u
PROJECT_DIR="$(cd "${PROJECT_DIR:-$PWD}" && pwd)" || exit 1        # the project folder: Data/ and Analysis/
if [ ! -d "$PROJECT_DIR/Analysis/ame/inputs" ]; then
  echo "Set PROJECT_DIR to the project folder (see the README): $PROJECT_DIR/Analysis/ame/inputs not found"
  exit 1
fi
export PROJECT_DIR
export SAFEGRAPH_DIR="${SAFEGRAPH_DIR:-$HOME/safegraph2_data}"
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1                     # the repository folder (scripts in code/)
W="${1:-18}"
LOGS="$SAFEGRAPH_DIR/derived/diag/logs"
mkdir -p "$LOGS"
echo "$W" > "$LOGS/workers"
export AME_DIAG=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

stop_all() {
  echo
  echo "Stopping the fits ..."
  pkill -f "code/ame_models"
  pkill -f "code/review5/review5_network"
  exit 130
}
trap stop_all INT TERM

# The change must apply to the installed amen: three iterations of the adjusted model with and without it.
echo "$(date '+%H:%M') checking the change to amen::ame ..."
if ! Rscript code/review5/review5_diag_refit.R check < /dev/null > "$LOGS/check.log" 2>&1; then
  echo "The check failed; see $LOGS/check.log"
  exit 1
fi
grep "^Diagonal" "$LOGS/check.log"

JOBS="$LOGS/jobs.txt"
: > "$JOBS"
add() { echo "$1|$2" >> "$JOBS"; }      # name|script and its arguments
# the unadjusted, adjusted, and race-adjusted models and their other chains
add model6 "code/ame_models.R 6"
add model5 "code/ame_models.R 5"
for r in m10 m6s2 m6s3 m6s4 m5s2 m5s3 m5s4; do add "$r" "code/ame_models_rev12.R $r"; done
for r in r_s2 r_s3 r_s4 typ_6; do add "$r" "code/review5/review5_network.R fit $r 1"; done
# the models with controls added one group at a time, models 1-4, and the population-center distances
for r in m7 m8 m9; do add "$r" "code/ame_models_rev12.R $r"; done
for r in s7_2 s7_3 s7_4 s8_2 s8_3 s8_4 s9_2 s9_3 s9_4 pc_6 pc_r; do
  add "$r" "code/review5/review5_network_more.R fit $r 1"
done
for k in 1 2 3 4; do add "model$k" "code/ame_models.R $k"; done
# sensitivity fits, the slowest first
for r in r2_6 r2_r r1_6 r1_r g0_6 g0_r ps_6 pw_6 f7_6 f5_6 f4_6 fo_6 f7_r f5_r f4_r fo_r spl_6 spl_r dif_6 dif_r \
         t20_6 t120_6 t20_r t120_r; do
  add "$r" "code/review5/review5_network.R fit $r 1"
done
# delete-one-cluster jackknife
for g in $(seq -w 1 40); do
  add "jk6_$g" "code/review5/review5_network.R fit jk6_$g 1"
  add "jkr_$g" "code/review5/review5_network.R fit jkr_$g 1"
done

total=$(wc -l < "$JOBS" | tr -d ' ')
echo "$(date '+%H:%M') $total fits, $W at a time; logs in $LOGS"
limit() {
  local w
  w=$(cat "$LOGS/workers" 2>/dev/null)
  case "$w" in
    '' | *[!0-9]*) echo "$W" ;;
    *) echo "$w" ;;
  esac
}
i=0
while IFS='|' read -r name cmd; do
  i=$((i + 1))
  while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$(limit)" ]; do sleep 20; done
  (
    Rscript $cmd < /dev/null > "$LOGS/$name.log" 2>&1
    echo "$(date '+%H:%M') [$i/$total] $name: $(tail -n 1 "$LOGS/$name.log")"
  ) &
done < "$JOBS"
wait

echo "$(date '+%H:%M') all fits finished; writing the summaries"
failed=$(grep -l -i -e "FAILED" -e "^Error" "$LOGS"/*.log 2>/dev/null | grep -v -e "/check.log" -e "/summary_" || true)
if [ -n "$failed" ]; then
  echo "These logs report an error (the summaries use the fits that exist):"
  echo "$failed"
fi
summarize() {      # name, then the script and its arguments
  local name=$1
  shift
  if Rscript "$@" < /dev/null > "$LOGS/summary_$name.log" 2>&1; then
    echo "  $name: summaries written"
  else
    echo "  $name: failed, see $LOGS/summary_$name.log"
  fi
}
summarize ame_models code/ame_models.R
summarize ame_models_rev12 code/ame_models_rev12.R summary
summarize review5_network code/review5/review5_network.R summary
summarize review5_network_more code/review5/review5_network_more.R summary
echo "$(date '+%H:%M') finished. Summaries in Analysis/diag/, fits in ~/safegraph2_data/derived/diag/"
