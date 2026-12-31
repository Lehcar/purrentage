#!/bin/bash
# Check the tool on a made-up cat family with known answers. Uses no real cat's DNA and never touches your cats.json.
#   tests/run_tests.sh quick   relatedness steps only: no downloads, about 3 minutes
#   tests/run_tests.sh         every step: needs the cat genome (downloaded on first use) and 8 GB of memory
# Each run gets its own new folder, output/test-DATE-TIME, which you can delete afterwards.
set -euo pipefail
cd "$(dirname "$0")/.."; ROOT=$PWD; MODE=${1:-full}; S=$ROOT/scripts
[ "$MODE" = quick ] || [ "$MODE" = full ] || { echo "usage: tests/run_tests.sh [quick|full]" >&2; exit 2; }
T=$ROOT/output/test-$(date +%Y%m%d-%H%M%S); mkdir -p "$ROOT/output"; mkdir "$T"
export PYTHONDONTWRITEBYTECODE=1; LOG=$T/log.txt; : > "$LOG"
# run PAIR OUTPUT_NAME COMMAND
run() { local pair=$1 out=$2; shift 2; CATS_CONFIG=$T/$pair.json CATS_OUTPUT=$T/$out "$@" >> "$LOG" 2>&1 || { echo "FAILED: $* on $pair. See $LOG" >&2; tail -5 "$LOG" >&2; exit 1; }; }
GENOME=(); ok=1
if [ "$MODE" = full ]; then
  echo '{"cats":[{"name":"a","sex":"F","gvcf":"-"},{"name":"b","sex":"M","gvcf":"-"}]}' > "$T/setup.json"
  CATS_CONFIG=$T/setup.json CATS_OUTPUT=$T/setup bash -c 'source scripts/lib/common.sh; annotation; genome'; GENOME=("$ROOT/reference/felCat9.fa")
fi
echo "Making the test cats..."; python3 tests/make_test_cats.py gvcf "$T" ${GENOME[@]+"${GENOME[@]}"}
echo "Settings..."; python3 tests/check_settings.py
if command -v strobealign > /dev/null && command -v bcftools > /dev/null; then
  echo "Alignment and standard genome..."; G=$T/standard; python3 tests/make_test_genome.py "$G"
  std() { CATS_CONFIG=$G/cats.json CATS_REFERENCE=$G/reference CATS_OUTPUT=$G/out "$@" >> "$LOG" 2>&1; }
  # without aligned reads, step 6 must stop and explain; alignment must ask first; an interrupted alignment must resume
  if std "$S/6_compare_to_standard.sh"; then echo "FAIL  step 6 ran without aligned reads"; ok=0; elif grep -q "align_reads.sh TestChild" "$LOG"; then echo "PASS  step 6 explains how to make aligned reads"; else echo "FAIL  no instructions for aligned reads"; ok=0; fi
  if std "$S/align_reads.sh" < /dev/null || ! grep -q "THIS TAKES A LONG TIME" "$LOG"; then echo "FAIL  alignment started without asking"; ok=0; else echo "PASS  alignment warns and asks first"; fi
  std env YES=1 PAIRS=300000 "$S/align_reads.sh" TestInbred || { echo "FAILED: align_reads.sh. See $LOG" >&2; tail -5 "$LOG" >&2; exit 1; }
  { gzip -dc "$G/TestChild.fastq.gz" || true; } 2> /dev/null | head -n 2400000 | gzip -1 > "$G/cut.gz"; mv "$G/TestChild.fastq.gz" "$G/full.gz"; { cat "$G/cut.gz"; printf '@cut_off\nACGT\n' | gzip; } > "$G/TestChild.fastq.gz"
  if std env YES=1 PAIRS=300000 "$S/align_reads.sh" TestChild; then echo "FAIL  a cut-off file was accepted"; ok=0; else echo "PASS  a cut-off file is refused"; fi
  mv "$G/full.gz" "$G/TestChild.fastq.gz"; std env YES=1 PAIRS=300000 "$S/align_reads.sh" TestChild || { echo "FAILED: resuming align_reads.sh. See $LOG" >&2; tail -5 "$LOG" >&2; exit 1; }
  grep -q "TestChild: aligning .* from piece" "$LOG" && echo "PASS  an interrupted alignment resumes" || { echo "FAIL  alignment did not resume"; ok=0; }
  std "$S/6_compare_to_standard.sh" || { echo "FAILED: step 6. See $LOG" >&2; tail -5 "$LOG" >&2; exit 1; }
  python3 tests/check_standard.py "$G" || ok=0
else echo "SKIP  alignment and step 6: strobealign or bcftools is not installed"; fi
echo "Relatedness..."; for p in siblings parent_child child_parent_no_ages unrelated; do run $p $p "$S/1_relatedness.sh"; done
echo "Simulations..."; for p in siblings parent_child child_parent_no_ages; do SECS=15 run $p $p "$S/4_simulate_relationship.sh"; done
cp "$T/siblings/simulation.txt" "$T/first.txt"; SECS=2 run siblings siblings "$S/4_simulate_relationship.sh"; kept=$(ls "$T"/siblings/simulation_*.txt)
if cmp -s "$T/first.txt" "$kept"; then echo "PASS  step 4 keeps the previous result"; else echo "FAIL  step 4 lost the previous result"; ok=0; fi; mv "$kept" "$T/siblings/simulation.txt"
echo "Simulations with known answers..."; mkdir "$T/known"; python3 tests/check_simulation.py "$T/siblings/relationship_sim" "$T/known" || ok=0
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
