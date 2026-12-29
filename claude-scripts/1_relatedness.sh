#!/bin/bash
# How much DNA do the two cats share, and is each one inbred?
# Needs: gVCFs. Takes a few minutes and about 0.5 GB in output/relatedness.
source "$(dirname "$0")/lib/common.sh"
need tabix python3 "${CC:-cc}"; need_gvcf; build extract_snps
D=$OUT/relatedness; mkdir -p "$D"; export OUT D GVCF1 GVCF2
seq 1 19 | xargs -P "$JOBS" -I{} sh -c '"$OUT/extract_snps" {} "$GVCF1" "$GVCF2" > "$D/{}.tsv" 2> "$D/{}.err"'
python3 "$LIB/relatedness.py" "$D" | tee "$OUT/relatedness.txt"
python3 "$LIB/sharing_states.py" "$D" | tee "$OUT/sharing.txt"
