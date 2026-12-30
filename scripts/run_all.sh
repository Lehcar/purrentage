#!/bin/bash
# Run every step the files in dna/ allow, starting with the quick ones, and say what is missing.
S=$(cd "$(dirname "$0")" && pwd); source "$S/lib/common.sh"; need_gvcf
fq=0; [ ${#FASTQ1[@]} -gt 0 ] && [ ${#FASTQ2[@]} -gt 0 ] && fq=1
[ $fq = 1 ] || echo "No raw reads for both cats: skipping step 3 (mitochondrial DNA) and the raw-read check in step 2."
std=0; for i in 1 2; do n="CAT$i" b="ALIGNED$i"; if [ -s "${!b}" ]; then std=1; else aligned_help "${!n}" "${!b}"; fi; done
step() { echo; echo "=== $1 ($(date +%T)) ==="; shift; "$@"; }
step "1. Relatedness" "$S/1_relatedness.sh"
if [ $fq = 1 ]; then step "3. Mitochondrial DNA" "$S/3_mitochondria.sh"; fi
if grep -q 'different 0\b' "$OUT/mitochondria.txt" 2>/dev/null && [ $fq = 1 ]; then export SAME_MT=${SAME_MT:-1}; fi
step "4. Relationship odds" "$S/4_simulate_relationship.sh"
step "5. KING cross-check" "$S/5_king.sh"
step "2. Health" "$S/2_health.sh"
if [ $std = 1 ]; then step "6. Comparison with the standard genome" "$S/6_compare_to_standard.sh"; fi
echo; echo "Done ($(date +%T)). Results are in $OUT"
