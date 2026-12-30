#!/bin/bash
# Used by align_reads.sh: align one piece of the reads (stdin) with settings from the environment.
set -euo pipefail
o=$W/pieces/$TAG.$1
strobealign --use-index -t "$JOBS" --interleaved -U -r 150 --rg-id "$TAG" --rg "SM:$CAT" --rg "LB:$TAG" --rg PL:ILLUMINA "$FA" /dev/stdin 2> "$o.log" | samtools view -1 -@1 -o "$o.part" -
samtools quickcheck "$o.part"; mv "$o.part" "$o.bam"; echo "$(date +%T) $TAG piece $(($1 + 1)) done" | tee -a "$W/progress.txt" >&2
