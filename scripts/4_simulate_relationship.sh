#!/bin/bash
# Estimate the odds of each relationship by simulating small, closed (inbred) cat colonies.
# Run 1_relatedness.sh first. Takes about a minute. Set SAME_MT=1 if 3_mitochondria.sh found a match.
# The odds depend heavily on the colony assumptions; do not use this for cats from a large outbred population.
source "$(dirname "$0")/lib/common.sh"
need python3 "${CC:-cc}"; build relationship_sim
OBS=$OUT/relatedness/observed.txt; [ -s "$OBS" ] || { echo "Run 1_relatedness.sh first." >&2; exit 1; }
D=$OUT/simulation; mkdir -p "$D"; SECS=${SECS:-55}; pids=()
for mode in 0 1 2; do for rep in 1 2; do
  "$OUT/relationship_sim" "$OBS" "$SEX1" "$SEX2" "$((mode * 10 + rep))" "$SECS" "$GAP_MIN" "$GAP_MAX" "$mode" "${SAME_MT:-0}" > "$D/$mode.$rep" & pids+=($!)
done; done
for p in "${pids[@]}"; do wait "$p"; done
{ python3 "$LIB/relationship_summary.py" "random fathers" "$D"/0.*
  python3 "$LIB/relationship_summary.py" "a new dominant male each year" "$D"/1.*
  python3 "$LIB/relationship_summary.py" "one long-term dominant male" "$D"/2.*; } | tee "$OUT/simulation.txt"
