#!/bin/bash
# Compare each cat with NCBI's standard cat genome (Fca126): how different, how inbred, is the cat related to the
# reference cat, published variants, and changes predicted to break genes. The reference is one cat, not a healthy ideal.
# Needs aligned reads in dna/ (see align_reads.sh). Takes about an hour per cat, plus a 750 MB download the first time.
source "$(dirname "$0")/lib/common.sh"
need samtools bcftools python3 curl "${CC:-cc}"
have=(); for i in 1 2; do n="CAT$i" b="ALIGNED$i"; if [ -s "${!b}" ]; then have+=("$i"); else aligned_help "${!n}" "${!b}"; fi; done
[ ${#have[@]} -gt 0 ] || exit 1
standard_genome; build depth_bins
P=$REF/panel; mkdir -p "$P"
[ -s "$P/omia_variants.tsv" ] || [ -s "$P/variants.json" ] || python3 "$LIB/omia_table.py" "$P/omia_variants.tsv"
[ -s "$P/variants.json" ] || python3 "$LIB/disease_flanks.py" "$P/omia_variants.tsv" "$P" > "$P/flanks.log"
region() { local i c a b lo=10; read -r i c a b <<< "$1"; [ "$c$SEX" != "${X}M" ] || lo=6     # a male has one X, so half the reads
  [ -s "$D/calls/$i.pass" ] || { bcftools mpileup -Ou -f "$FA" -r "$c:$a-$b" -q 20 -Q 15 -d 250 -a AD,DP "$BAM" 2> "$D/calls/$i.log" | bcftools call -mv -Ou | bcftools view -t "$c:$a-$b" -Oz -o "$D/calls/$i.vcf.gz"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%AD]\t%QUAL\n' "$D/calls/$i.vcf.gz" | awk -v lo="$lo" -v hi="$HI" -v x="$X" -v sex="$SEX" -f "$LIB/standard_filter.awk" > "$D/calls/$i.part"; mv "$D/calls/$i.part" "$D/calls/$i.pass"; }
  [ -s "$D/depth/$i.txt" ] || { samtools depth -a -r "$c:$a-$b" -q 15 -Q 20 "$BAM" | "$OUT/depth_bins" "$lo" "$HI" > "$D/depth/$i.part"; mv "$D/depth/$i.part" "$D/depth/$i.txt"; }; }
export -f region; export D BAM SEX HI X=NC_058386.1 FA LIB OUT
for i in "${have[@]}"; do
  n="CAT$i" b="ALIGNED$i" s="SEX$i"; CAT=${!n} BAM=${!b} SEX=${!s}; D=$OUT/standard/$CAT; mkdir -p "$D"/{calls,depth}
  samtools quickcheck "$BAM"; [ -s "$BAM.csi" ] || [ -s "$BAM.bai" ] || { echo "$CAT: indexing..."; samtools index -c "$BAM"; }
  read -r c len _ < "$FA.fai"
  samtools view -H "$BAM" | grep -q "SN:$c[[:space:]]*LN:$len\b" || { echo "$BAM was not aligned to GCF_018350175.1 with NCBI chromosome names (see README)." >&2; exit 1; }
  # typical depth: 1 in 50 of the 1 Mb blocks outside the X
  M=$(awk -v x="$X" '/^NC_0583/&&$1!=x{for(a=1;a<$2;a+=1e6)if(n++%50==0)printf "%s:%d-%d\n",$1,a,a+99999}' "$FA.fai" | while read -r r; do samtools depth -a -r "$r" -q 15 -Q 20 "$BAM"; done | cut -f3 | sort -n | awk '{a[NR]=$1}END{print a[int((NR+1)/2)]+0}')
  HI=$((M < 20 ? 60 : M * 2)); echo "$CAT: $M reads at a typical spot. Finding differences..."
  [ "$M" -ge 15 ] || echo "WARNING: fewer than 15 reads per spot; many differences will be missed." >&2
  awk '/^NC_0583/{for(a=1;a<=$2;a+=2e7){b=a+2e7-1;if(b>$2)b=$2;printf "%04d %s %d %d\n",++i,$1,a,b}}' "$FA.fai" > "$D/regions.txt"
  xargs -P "$JOBS" -I{} bash -c 'set -euo pipefail; region "$1"' _ {} < "$D/regions.txt"
  while read -r r _; do cat "$D/calls/$r.pass"; done < "$D/regions.txt" > "$D/differences.tsv"
  python3 "$LIB/standard_genes.py" "$D" "$FA" "$REF/fca126/genomic.gtf.gz" > "$D/genes.txt" & a=$!
  python3 "$LIB/standard_summary.py" "$CAT" "$SEX" "$D" "$FA" "$BAM" "$P/variants.json" > "$D/summary.txt" & c=$!
  wait $a; wait $c; cat "$D/summary.txt" "$D/genes.txt" | tee "$OUT/standard_$CAT.txt"; echo
done
