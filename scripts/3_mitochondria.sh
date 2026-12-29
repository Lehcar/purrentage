#!/bin/bash
# Compare mitochondrial DNA (inherited only from the mother), using the raw FASTQ files.
# gVCFs are not reliable here: cats carry old mitochondrial copies in their regular chromosomes.
# A clear difference rules out a shared mother; a match only shows a shared maternal line.
# Takes about 15-30 minutes and several GB of disk.
source "$(dirname "$0")/lib/common.sh"
need samtools minimap2 python3 curl "${CC:-cc}"; need_fastq; genome; build fish_reads
D=$OUT/mitochondria; mkdir -p "$D"; cd "$D"
# the molecule is a circle, so repeat its first 400 bases at the end
samtools faidx "$REF/felCat9.fa" chrM | awk 'NR>1{s=s toupper($0)}END{print ">chrM\n" s substr(s,1,400)}' > chrMx.fa
samtools faidx chrMx.fa
one() { local n="CAT$1"; n=${!n}
  [ -s "$n.fq" ] || fish "$1" chrMx.fa "$n.fq"
  minimap2 -t 3 -ax sr chrMx.fa "$n.fq" 2> "$n.log" | samtools view -u -f 2 -F 2308 -e '[NM]<=12 && qlen-sclen>=100' - | samtools sort -o "$n.part.bam" - && mv "$n.part.bam" "$n.bam"
  samtools index "$n.bam"; }
echo "Reading the raw files..."; both one
python3 "$LIB/mt_compare.py" "$CAT1" "$CAT2" | tee "$OUT/mitochondria.txt"
