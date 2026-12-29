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
# fish CAT_NUMBER TARGETS OUTPUT: keep read pairs resembling the targets, from all of a cat's FASTQs
fish() { local v="FASTQ$1[@]" f; for f in "${!v}"; do gzip -dc "$f" | "$OUT/fish_reads" "$2" || { echo "Problem reading $f" >&2; return 1; }; done > "$3.part" && mv "$3.part" "$3"; }
both() { "$@" 1 & local a=$!; "$@" 2 & local b=$!; local rc=0; wait $a || rc=$?; wait $b || rc=$?; return $rc; }   # run "cmd 1" and "cmd 2" together
