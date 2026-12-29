#!/bin/bash
# Cross-check with KING: the standard kinship score, and --ibdseg (long shared blocks).
# Run 1_relatedness.sh first. KING skips --ibdseg for two samples, so simulated filler cats are added;
# they also act as controls. Treat KING's relationship label with caution if the cats are inbred.
source "$(dirname "$0")/lib/common.sh"
need king python3; [ -s "$OUT/relatedness/medians.txt" ] || { echo "Run 1_relatedness.sh first." >&2; exit 1; }
D=$OUT/king; mkdir -p "$D"; cd "$D"
python3 "$LIB/make_plink.py" "$OUT/relatedness" cats
king -b cats.bed --kinship --prefix standard > standard.log
for r in 1 2; do python3 "$LIB/add_filler_cats.py" cats "padded$r" 8 "$r" "$r"
  king -b "padded$r.bed" --ibdseg --sexchr 19 --prefix "segments$r" > "segments$r.log"; done
{ echo "Standard score (KING-robust)"; cat standard.kin0
  for r in 1 2; do echo; echo "KING --ibdseg, site subset $r"; [ -f "segments$r.seg" ] && cat "segments$r.seg" || echo "(no IBD segments found)"; done; } | tee "$OUT/king.txt"
