#!/bin/bash
# Estimate the odds of each relationship by simulating small, closed (inbred) cat colonies.
# Run 1_relatedness.sh first. Takes about a minute. Set SAME_MT=1 if 3_mitochondria.sh found a match.
# MT_MATCH is the chance that unrelated cats match (default 0.012, for the whole mitochondrial sequence).
# MIXED is the highest share of litters with two fathers (default 0.8; each colony draws its own share up to this). 0 = one father each.
# START_CATS, COLONY_SIZE, LITTER_SIZE, YEARS_TO_SIMULATE (ranges, or one number), DEATH_RATE (yearly) and MAX_AGE describe the colony. See docs/simulation.md.
# Uses the cats' ages if both have "age_years" in cats.json; otherwise allows an age gap of up to 6 years either way.
# Shows the odds under five assumptions about how the group bred. Trust what they agree on.
# The odds depend heavily on the colony assumptions; do not use this for cats from a large outbred population.
source "$(dirname "$0")/lib/common.sh"
need python3 "${CC:-cc}"; build relationship_sim
OBS=$OUT/relatedness/observed.txt; [ -s "$OBS" ] || { echo "Run 1_relatedness.sh first." >&2; exit 1; }
COLONY=("${MIXED:-0.8}" "${START_CATS:-2-5}" "${COLONY_SIZE:-6-24}" "${LITTER_SIZE:-1-4}" "${DEATH_RATE:-0.1}" "${YEARS_TO_SIMULATE:-6-12}" "${MAX_AGE:-10}")
settings=$("$OUT/relationship_sim" "$OBS" "$SEX1" "$SEX2" 1 0 "$GAP_MIN" "$GAP_MAX" -1 0 "${MT_MATCH:-0.012}" "${COLONY[@]}")   # stops here if a setting is not valid
D=$OUT/simulation; mkdir -p "$D"; SECS=${SECS:-55}; pids=()
for mode in 0 1 2 3 4; do for rep in 1 2; do
  "$OUT/relationship_sim" "$OBS" "$SEX1" "$SEX2" "$((mode * 10 + rep))" "$SECS" "$GAP_MIN" "$GAP_MAX" "$mode" "${SAME_MT:-0}" "${MT_MATCH:-0.012}" "${COLONY[@]}" > "$D/$mode.$rep" & pids+=($!)
done; done
for p in "${pids[@]}"; do wait "$p"; done
if [ "$GAP_MIN" = "$GAP_MAX" ]; then
  if [ "$GAP_MIN" -eq 0 ]; then ages="Age gap used: 0 years (same age, from cats.json)"
  elif [ "$GAP_MIN" -gt 0 ]; then ages="Age gap used: $GAP_MIN year(s) ($CAT1 older than $CAT2, from cats.json)"
  else ages="Age gap used: ${GAP_MIN#-} year(s) ($CAT2 older than $CAT1, from cats.json)"; fi
else ages="Ages not given for both cats: allowed an age gap of up to $GAP_MAX years either way"; fi
# keep the previous result, named by when it was made
if [ -s "$OUT/simulation.txt" ]; then old=simulation_$(date -r "$OUT/simulation.txt" +%Y%m%d-%H%M%S).txt; mv "$OUT/simulation.txt" "$OUT/$old"; echo "Previous result kept as $old" >&2; fi
{ echo "$ages"; echo "$settings"
  python3 "$LIB/relationship_summary.py" "random fathers" "$D"/0.*
  python3 "$LIB/relationship_summary.py" "a new dominant male each year" "$D"/1.*
  python3 "$LIB/relationship_summary.py" "one long-term dominant male" "$D"/2.*
  python3 "$LIB/relationship_summary.py" "random fathers, and an unrelated male sometimes joins" "$D"/3.*
  python3 "$LIB/relationship_summary.py" "random fathers, avoiding close relatives" "$D"/4.*; } | tee "$OUT/simulation.txt"
