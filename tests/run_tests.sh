#!/bin/bash
# Check the tool on a made-up cat family with known answers. Uses no real cat's DNA and never touches your cats.json.
#   tests/run_tests.sh quick   relatedness steps only: no downloads, about 2 minutes
#   tests/run_tests.sh         every step: needs the cat genome (downloaded on first use) and 8 GB of memory
# Each run gets its own new folder, output/test-DATE-TIME, which you can delete afterwards.
set -euo pipefail
cd "$(dirname "$0")/.."; ROOT=$PWD; MODE=${1:-full}; S=$ROOT/scripts
[ "$MODE" = quick ] || [ "$MODE" = full ] || { echo "usage: tests/run_tests.sh [quick|full]" >&2; exit 2; }
T=$ROOT/output/test-$(date +%Y%m%d-%H%M%S); mkdir -p "$ROOT/output"; mkdir "$T"
export PYTHONDONTWRITEBYTECODE=1; LOG=$T/log.txt; : > "$LOG"
# run PAIR OUTPUT_NAME COMMAND
run() { local pair=$1 out=$2; shift 2; CATS_CONFIG=$T/$pair.json CATS_OUTPUT=$T/$out "$@" >> "$LOG" 2>&1 || { echo "FAILED: $* on $pair. See $LOG" >&2; tail -5 "$LOG" >&2; exit 1; }; }
GENOME=()
if [ "$MODE" = full ]; then
  echo '{"cats":[{"name":"a","sex":"F","gvcf":"-"},{"name":"b","sex":"M","gvcf":"-"}]}' > "$T/setup.json"
  CATS_CONFIG=$T/setup.json CATS_OUTPUT=$T/setup bash -c 'source scripts/lib/common.sh; annotation; genome'; GENOME=("$ROOT/reference/felCat9.fa")
fi
echo "Making the test cats..."; python3 tests/make_test_cats.py gvcf "$T" ${GENOME[@]+"${GENOME[@]}"}
echo "Settings..."; python3 tests/check_settings.py
echo "Relatedness..."; for p in siblings parent_child child_parent_no_ages unrelated; do run $p $p "$S/1_relatedness.sh"; done
echo "Simulations..."; for p in siblings parent_child child_parent_no_ages; do SECS=15 run $p $p "$S/4_simulate_relationship.sh"; done
echo "Simulations with known answers..."; mkdir "$T/known"; ok=1; python3 tests/check_simulation.py "$T/siblings/relationship_sim" "$T/known" || ok=0
if [ "$MODE" = full ]; then
  echo "Health, gVCFs only..."; RAW=0 run siblings siblings_gvcf "$S/2_health.sh"
  echo "Making raw reads..."; python3 tests/make_test_cats.py reads "$T" "${GENOME[0]}" reference/panel/targets.fa
  echo "Health, raw reads..."; for p in siblings unrelated; do run $p $p "$S/2_health.sh"; done
  echo "Mitochondria and KING..."; pids=()
  for p in siblings unrelated; do run $p $p "$S/3_mitochondria.sh" & pids+=($!); done
  if command -v king > /dev/null; then for p in siblings parent_child; do run $p $p "$S/5_king.sh" & pids+=($!); done; fi
  for p in "${pids[@]}"; do wait "$p"; done
fi
echo; python3 tests/check_results.py "$T" "$MODE" "$ROOT/reference" || ok=0
[ "$ok" = 1 ] || { echo "SOME CHECKS FAILED"; exit 1; }
