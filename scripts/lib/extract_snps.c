/* Walk two single-sample gVCFs side by side over one chromosome and print every
 * SNP site where at least one cat carries a non-reference allele.
 *
 * Usage:  extract_snps CHROM cat1.gvcf.gz cat2.gvcf.gz > out.tsv
 * Needs `tabix` on PATH and a .tbi index next to each gVCF. Input is only read.
 *
 * Output columns: chrom pos  gt1 gt2  gq1 gq2  dp1 dp2  ref1 alt1 ref2 alt2
 *   gt  = copies of the variant allele (0, 1, 2)
 *   gq  = genotype quality, dp = read depth, ref/alt = reads for each allele
 * A cat counts as 0 copies only if its gVCF has a hom-ref block over the site.
 * Indels and multi-allelic sites are skipped.
 * Also prints to stderr: "callable CHROM N", the bases with genotype quality >= 20 in both cats.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define END_OF_FILE (1L << 60)

typedef struct {
    FILE *pipe;
    char *line;
    size_t cap;
    long start, end;       /* reference span of the current record */
    char alt;
    int gt, gq, dp, ref_reads, alt_reads;
    int usable;            /* hom-ref block or simple SNP */
    int is_snp;
} Reader;

static void next_record(Reader *r) {
    if (getline(&r->line, &r->cap, r->pipe) < 0) {
        r->start = r->end = END_OF_FILE;
        return;
    }
    char *f[10] = {0}, *p = r->line;
    int n = 0;
    f[n++] = p;
    while (n < 10 && (p = strchr(p, '\t'))) { *p++ = 0; f[n++] = p; }
    if (n < 10) { fprintf(stderr, "malformed record\n"); exit(1); }

    char *ref = f[3], *alt = f[4], *info = f[7];
    r->start = atol(f[1]);
    r->end = r->start + (long)strlen(ref) - 1;
    r->usable = r->is_snp = r->gt = r->gq = r->dp = 0;
    r->ref_reads = r->alt_reads = 0;
    r->alt = '.';

    /* pair FORMAT keys with sample values */
    char *key = f[8], *val = f[9], *gt = NULL, *ad = NULL;
    while (key && val) {
        char *k2 = strchr(key, ':'), *v2 = strchr(val, ':');
        if (k2) *k2++ = 0;
        if (v2) *v2++ = 0;
        if (!strcmp(key, "GT")) gt = val;
        else if (!strcmp(key, "GQ")) r->gq = atoi(val);
        else if (!strcmp(key, "DP")) r->dp = atoi(val);
        else if (!strcmp(key, "AD")) ad = val;
        key = k2; val = v2;
    }

    if (!strcmp(alt, "<NON_REF>")) {            /* hom-ref block */
        if (gt && !(gt[0] == '0' && (!gt[1] || ((gt[1] == '/' || gt[1] == '|') && gt[2] == '0')))) return;
        for (char *e = strstr(info, "END="); e; e = strstr(e + 1, "END=")) {
            if (e == info || e[-1] == ';') { r->end = atol(e + 4); break; }
        }
        r->ref_reads = r->dp;
        r->usable = 1;
    } else if (!ref[1] && alt[0] != '*' && alt[1] == ',' && alt[2] == '<' && gt && strlen(gt) >= 3
               && (gt[0] == '0' || gt[0] == '1') && (gt[1] == '/' || gt[1] == '|') && (gt[2] == '0' || gt[2] == '1')) {
        r->usable = r->is_snp = 1;
        r->alt = alt[0];
        r->gt = (gt[0] == '1') + (gt[2] == '1');
        if (ad) sscanf(ad, "%d,%d", &r->ref_reads, &r->alt_reads);
    }
}

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: %s CHROM cat1 cat2\n", argv[0]); return 2; }
    Reader a = {0}, b = {0}, *r[2] = {&a, &b};
    char cmd[4096];
    for (int i = 0; i < 2; i++) {
        snprintf(cmd, sizeof cmd, "tabix '%s' '%s'", argv[2 + i], argv[1]);
        if (!(r[i]->pipe = popen(cmd, "r"))) { perror("tabix"); return 1; }
        next_record(r[i]);
    }
    long callable = 0;
    while (a.start < END_OF_FILE && b.start < END_OF_FILE) {
        long lo = a.start > b.start ? a.start : b.start;
        long hi = a.end < b.end ? a.end : b.end;
        if (lo <= hi && a.usable && b.usable && a.gq >= 20 && b.gq >= 20) callable += hi - lo + 1;
        int different_alts = a.is_snp && b.is_snp && a.alt != b.alt;
        if (lo <= hi && a.usable && b.usable && !different_alts && (a.gt || b.gt))
            printf("%s\t%ld\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", argv[1], lo,
                   a.gt, b.gt, a.gq, b.gq, a.dp, b.dp,
                   a.ref_reads, a.alt_reads, b.ref_reads, b.alt_reads);
        next_record(a.end <= b.end ? &a : &b);
    }
    fprintf(stderr, "callable %s %ld\n", argv[1], callable);
    /* drain, then make sure tabix did not fail part-way */
    int bad = 0;
    for (int i = 0; i < 2; i++) {
        while (getline(&r[i]->line, &r[i]->cap, r[i]->pipe) >= 0) {}
        if (pclose(r[i]->pipe) != 0) bad = 1;
    }
    if (bad) fprintf(stderr, "ERROR: tabix failed on chromosome %s\n", argv[1]);
    return bad;
}
