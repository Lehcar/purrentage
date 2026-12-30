#!/bin/bash
# Check both cats for published health and trait variants, plus heart and clotting genes.
# Works from the gVCFs. If cats.json lists FASTQ files, each position is re-checked in the raw reads
# (about 30-60 minutes, 8 GB of memory and about 20 GB of disk). Set RAW=0 to skip that.
# Downloads the cat genome and public variant lists; your cats' DNA is never uploaded.
source "$(dirname "$0")/lib/common.sh"
need tabix samtools minimap2 python3 curl "${CC:-cc}"; need_gvcf; annotation; genome
P=$REF/panel; D=$OUT/health; mkdir -p "$P" "$D"
[ -s "$P/omia_variants.tsv" ] || python3 "$LIB/omia_table.py" "$P/omia_variants.tsv"
[ -s "$P/variants.json" ] || python3 "$LIB/disease_flanks.py" "$P/omia_variants.tsv" "$P" > "$P/flanks.log"
[ -s "$P/flanks.paf" ] || { minimap2 -I 1G -c --secondary=no -x sr "$REF/felCat9.fa" "$P/flanks.fa" > "$P/flanks.part" 2> "$P/minimap2.log" && mv "$P/flanks.part" "$P/flanks.paf"; }
python3 "$LIB/panel_genotype.py" "$P" "$D/panel.json"

if [ "${RAW:-1}" = 1 ] && [ ${#FASTQ1[@]} -gt 0 ] && [ ${#FASTQ2[@]} -gt 0 ]; then
  build fish_reads
  pull() { local n="CAT$1"; [ -s "$D/${!n}.bam" ] || [ -s "$D/${!n}.fq" ] || fish "$1" "$P/targets.fa" "$D/${!n}.fq"; }
  echo "Reading the raw files..."; both pull
  if [ ! -s "$D/$CAT1.bam" ] || [ ! -s "$D/$CAT2.bam" ]; then
    # with little memory (such as Docker's default), use a smaller index that samples the genome half as densely: about 7 GB instead of 9.
    # (minimap2's --split-prefix needs less still, but wrote broken SAM lines on real data)
    if [ "$(memory_gb)" -ge 12 ]; then MMI=$REF/felCat9.mmi index=() batch=500M sortmem=400M; else MMI=$REF/felCat9.small.mmi index=(-w 21) batch=100M sortmem=150M; fi
    [ -s "$MMI" ] || { minimap2 -t "$JOBS" -x sr ${index[@]+"${index[@]}"} -I 4G -d "$MMI.part" "$REF/felCat9.fa" 2>> "$P/minimap2.log"; mv "$MMI.part" "$MMI"; }
    for n in "$CAT1" "$CAT2"; do   # one at a time, to limit memory
      [ -s "$D/$n.bam" ] || { echo "Aligning $n..."
        minimap2 -t "$JOBS" -K $batch -ax sr "$MMI" "$D/$n.fq" 2>> "$D/minimap2.log" | samtools view -u -F 2308 -q 10 - |
          samtools sort -m $sortmem -@1 -o "$D/$n.part.bam" -; mv "$D/$n.part.bam" "$D/$n.bam"; }
    done
  fi
  for n in "$CAT1" "$CAT2"; do samtools index "$D/$n.bam"; done
  python3 "$LIB/panel_raw.py" "$D/panel.json" "$D"
fi
python3 "$LIB/health_summary.py" "$D/panel.json" | tee "$OUT/health.txt"
# details, run together
python3 "$LIB/disease_large_check.py" "$P" > "$OUT/health_large_deletions.txt" & a=$!
python3 "$LIB/gene_check.py" > "$OUT/health_heart_clotting_genes.txt" & b=$!
python3 "$LIB/known_variants.py" > "$OUT/health_heart_clotting_known.txt" & c=$!
wait $a; wait $b; wait $c
echo; echo "More detail: $OUT/health_*.txt"
