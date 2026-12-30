#!/bin/bash
# Make the aligned reads that step 6 needs, from the raw FASTQ files. Usage: scripts/align_reads.sh [CAT_NAME]
# WARNING: slow. Expect several hours per cat, often overnight, about 12 GB of memory and up to 200 GB of free disk.
# You only do this once per cat. If it is interrupted, run it again and it carries on from the last finished piece.
# Saves dna/.../NAME.fca126.bam next to the cat's gVCF. YES=1 skips the question.
source "$(dirname "$0")/lib/common.sh"
need strobealign samtools python3 "${CC:-cc}"
todo=(); for i in 1 2; do n="CAT$i" b="ALIGNED$i" q="FASTQ$i[@]"; reads=("${!q+${!q}}")
  [ $# -eq 0 ] || [ "$1" = "${!n}" ] || continue
  if [ -s "${!b}" ]; then echo "${!n}: already has aligned reads (${!b})"; elif [ -z "${reads[0]:-}" ]; then echo "${!n}: no raw reads listed in cats.json (\"fastq\")" >&2
  else todo+=("$i"); fi; done
[ ${#todo[@]} -gt 0 ] || { echo "Nothing to align."; exit 0; }
cat >&2 <<T

  *** THIS TAKES A LONG TIME ***
  Aligning a whole genome usually takes several hours per cat, and often runs overnight.
  Keep the computer plugged in and awake. It needs about 12 GB of memory and up to 200 GB of free disk space per cat.
  You only need to do it once. If it stops, run the same command again to carry on.

T
if [ "${YES:-0}" != 1 ]; then read -r -p "Continue? [y/N] " a || a=n; case $a in y|Y|yes) ;; *) echo "Stopped. Set YES=1 to skip this question."; exit 1;; esac; fi
standard_genome; build split_reads
size=$(awk '{s+=$2}END{printf "%d", s/1e6}' "$FA.fai"); want=$((2 + size * 9 / 2500)); have=$(memory_gb)
if [ "$have" -lt "$want" ]; then
  echo "Aligning needs about $want GB of memory, but only $have GB is available." >&2
  [ ! -e /.dockerenv ] || echo "In Docker Desktop, raise it under Settings > Resources > Memory, or run this script outside Docker (see README)." >&2
  exit 1; fi
[ -s "$FA.r150.sti" ] || { echo "Building the index..."; strobealign --create-index -r 150 -t "$JOBS" "$FA" 2> "$REF/fca126/index.log"; }
export W CAT TAG FA JOBS
PAIRS=${PAIRS:-6000000}     # small pieces: long runs slow down badly when memory is tight
sort_one() { local n; n=$(basename "$1" .bam); samtools fixmate -m -u "$1" - | samtools sort -l 1 -m 700M -@2 -T "$W/sorted/$n.tmp" -o "$W/sorted/$n.part" - 2>> "$W/sort.log"; mv "$W/sorted/$n.part" "$W/sorted/$n.bam"; rm -f "$1"; }
export -f sort_one
for i in "${todo[@]}"; do
  n="CAT$i" b="ALIGNED$i" q="FASTQ$i[@]"; CAT=${!n}; W=$OUT/align/$CAT; mkdir -p "$W"/{pieces,sorted}
  k=0; for f in "${!q}"; do k=$((k + 1)); TAG=L$k; [ -e "$W/$TAG.done" ] && continue
    p=0; while [ -s "$W/pieces/$TAG.$p.bam" ]; do p=$((p + 1)); done
    echo "$CAT: aligning $(basename "$f")$([ "$p" = 0 ] || echo ", from piece $((p + 1))"). Progress: $W/progress.txt"
    gzip -dc "$f" | "$OUT/split_reads" "$PAIRS" "$p" "'$LIB/align_piece.sh'"; touch "$W/$TAG.done"; done
  echo "$CAT: sorting..."; find "$W/pieces" -name '*.bam' -print0 | xargs -0 -P 2 -I{} bash -c 'set -euo pipefail; sort_one "$1"' _ {}
  echo "$CAT: combining and marking duplicates..."
  samtools merge -f -@2 -u - "$W"/sorted/*.bam | samtools markdup -c -@4 -T "$W/md" --write-index -f "$W/duplicates.txt" -O bam,level=1 - "$W/all.part.bam"
  samtools quickcheck "$W/all.part.bam"; mv "$W/all.part.bam.csi" "${!b}.csi"; mv "$W/all.part.bam" "${!b}"
  rm -f "$W"/sorted/*.bam; echo "$CAT: saved ${!b}"
done
