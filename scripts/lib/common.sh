# Sourced by the numbered scripts.
set -euo pipefail
LIB=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PYTHONDONTWRITEBYTECODE=1
settings=$(python3 "$LIB/config.py"); eval "$settings"
mkdir -p "$OUT" "$REF"
JOBS=${JOBS:-$( (nproc || sysctl -n hw.ncpu) 2>/dev/null | head -1)}
need() { local t; for t in "$@"; do command -v "$t" >/dev/null || { echo "Missing tool: $t (see environment.yml)" >&2; exit 1; }; done; }
need_gvcf() { local f; for f in "$GVCF1" "$GVCF2"; do
  [ -s "$f" ] || { echo "File not found: $f (check cats.json)" >&2; exit 1; }
  [ -s "$f.tbi" ] || { echo "Index not found: $f.tbi. Make it with: tabix -p vcf '$f'" >&2; exit 1; }
  # the scripts expect felCat9 with chromosomes named 1-19 (A1 ... F2, X)
  tabix -H "$f" | grep '^##contig=<ID=1,length=242100913' >/dev/null || { echo "$f does not look like felCat9 with chromosomes named 1-19 (see README)." >&2; exit 1; }; done; }
need_fastq() { [ ${#FASTQ1[@]} -gt 0 ] && [ ${#FASTQ2[@]} -gt 0 ] || { echo "This step needs raw FASTQ files for both cats (\"fastq\" in cats.json)." >&2; exit 1; }; }
build() { "${CC:-cc}" -O3 -o "$OUT/$1" "$LIB/$1.c" -lm; }
fetch() { [ -s "$2" ] || { echo "Downloading $(basename "$2")"; curl -fsSL -o "$2.part" "$1" && mv "$2.part" "$2"; }; }
annotation() { fetch https://hgdownload.soe.ucsc.edu/goldenPath/felCat9/bigZips/genes/felCat9.ncbiRefSeq.gtf.gz "$REF/felCat9.ncbiRefSeq.gtf.gz"; }
genome() { fetch https://hgdownload.soe.ucsc.edu/goldenPath/felCat9/bigZips/felCat9.fa.gz "$REF/felCat9.fa.gz"
  [ -s "$REF/felCat9.fa" ] || { gzip -dc "$REF/felCat9.fa.gz" > "$REF/felCat9.fa.part" && mv "$REF/felCat9.fa.part" "$REF/felCat9.fa"; }
  [ -s "$REF/felCat9.fa.fai" ] || samtools faidx "$REF/felCat9.fa"; }
# NCBI's standard cat genome (Fca126) and its genes, for step 6 and align_reads.sh
FA=$REF/fca126/genomic.fa
standard_genome() { local u=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/018/350/175/GCF_018350175.1_F.catus_Fca126_mat1.0/GCF_018350175.1_F.catus_Fca126_mat1.0_genomic
  mkdir -p "$REF/fca126"; [ -s "$REF/fca126/genomic.gtf.gz" ] || fetch "$u.gtf.gz" "$REF/fca126/genomic.gtf.gz"
  [ -s "$FA" ] || { fetch "$u.fna.gz" "$REF/fca126/genomic.fna.gz"; gzip -dc "$REF/fca126/genomic.fna.gz" > "$FA.part" && mv "$FA.part" "$FA"; }
  [ -s "$FA.fai" ] || samtools faidx "$FA"; }
aligned_help() { cat >&2 <<T

$1 has no aligned reads yet, so step 6 (comparison with the standard genome) will be skipped.
  Expected file: $2
  - If your lab gave you a BAM aligned to GCF_018350175.1 (F.catus_Fca126_mat1.0), put it there.
  - Otherwise, make it from the raw reads:  scripts/align_reads.sh $1
    WARNING: this takes a very long time, usually several hours per cat and often overnight.

T
}
# memory this computer (or Docker) has, in GB
memory_gb() { if [ -r /proc/meminfo ]; then local m l; m=$(awk '/^MemTotal/{print int($2/1048576+.5)}' /proc/meminfo); l=$(cat /sys/fs/cgroup/memory.max 2>/dev/null || true)
  case $l in ''|max) ;; *) l=$((l / 1073741824)); [ "$l" -ge "$m" ] || m=$l;; esac; echo "$m"; else echo $(($(sysctl -n hw.memsize) / 1073741824)); fi; }
# fish CAT_NUMBER TARGETS OUTPUT: keep read pairs resembling the targets, from all of a cat's FASTQs
fish() { local v="FASTQ$1[@]" f; for f in "${!v}"; do gzip -dc "$f" | "$OUT/fish_reads" "$2" || { echo "Problem reading $f" >&2; return 1; }; done > "$3.part" && mv "$3.part" "$3"; }
both() { "$@" 1 & local a=$!; "$@" 2 & local b=$!; local rc=0; wait $a || rc=$?; wait $b || rc=$?; return $rc; }   # run "cmd 1" and "cmd 2" together
