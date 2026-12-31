/* Simulate small cat colonies and ask: among pairs of cats whose DNA sharing resembles
 * the two real cats, what is the true relationship? (approximate Bayesian computation;
 * the answers depend on the assumptions about how the colony bred)
 *
 * Usage: relationship_sim TARGETS SEX1 SEX2 SEED SECONDS MINGAP MAXGAP MODE [SAME_MT] [MT_MATCH] [MIXED] [START] [ROOM] [LITTER] [DEATHS] [YEARS] [MAX_AGE]
 *        MODE -1 only checks the settings and prints them.
 *        relationship_sim sample:N ...same...     prints N random pairs with their true relationship, for testing
 * TARGETS   observed.txt from sharing_states.py: 12 window fractions, X match (-1 = none), 5 segment counts.
 *           May hold several lines; each is then compared separately.
 * SEX       F or M.  GAP = years cat 2 is younger than cat 1 (negative = older)
 * MODE      0 random fathers; 1 new dominant male each year; 2 dominant male until he dies;
 *           3 random fathers, and an unrelated male joins in about 3 years out of 10;
 *           4 random fathers, but no matings between parent and child or (half) siblings if there is a choice
 * SAME_MT   1 = keep only pairs with matching mitochondrial DNA
 * MT_MATCH  chance that two unrelated founders have matching mitochondrial DNA. The default, 0.012, is for a complete match
 *           across the whole molecule: 1.2% of pairs among 133 complete cat genomes in GenBank (December 2026).
 *           For a short control-region test use about 0.12 (Grahn et al. 2011).
 * MIXED     highest share of litters where the mother mates with two males. Each colony draws its own share from 0 to this;
 *           0 = one father per litter. The default, 0.8, spans the 0-22% of litters with several fathers in rural cats
 *           and 70-83% in urban cats (Say et al. 1999). Each kitten of a mixed litter has either father with equal chance.
 * START     unrelated starting cats, 2-5 by default. Each colony draws its own number from the range; one number fixes it.
 * ROOM      most living cats a colony can hold, 6-24 by default, drawn the same way.
 * LITTER    average litter size, 1-4 by default, drawn the same way; decimals allowed.
 * DEATHS    chance that a cat dies each year, 0.1 by default.
 * YEARS     how long the colony runs, 6-12 by default, drawn the same way as START.
 * MAX_AGE   age at which every cat dies, 10 by default.
 *
 * Output: "PAIR target distance relationship" for the closest pairs, "TOTAL relationship pairs" (before looking
 * at any DNA) and "ELIGIBLE pairs" (after the mitochondrial filter).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

static uint64_t s;
static inline uint64_t rn(void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; }
static inline double u(void) { return (rn() >> 11) / 9007199254740992.0; }
static inline int ri(int n) { return (int)(u() * n); }

/* The genome is cut into 5 Mb steps. Chromosome sizes (Mb), then map lengths (cM, both sexes averaged) from Li et al. 2016,
 * G3 6(6):1607-1616, Table 1; X is outside the pseudoautosomal region. Female and male maps differ: 5,857 and 3,415 cM. */
static const int MB[19] = {242,171,143,208,155,150,145,223,161,118,90,97,97,63,64,45,72,86,131};
static const double CM[19] = {414.6,315.8,275.5,305.4,267.2,278.0,276.0,424.1,244.0,231.5,208.5,199.6,216.5,204.9,159.6,126.9,158.3,157.1,109.0};
#define FEMALE_MAP 5857.0
#define MALE_MAP 3415.0
enum { MAXC = 2000, ML = 520, MALE = 0, FEMALE = 1 };
static int L, A0, first[ML];                 /* loci, autosomal loci, 1 = first on its chromosome */
static double cross[2][ML];                  /* chance of a switch before this locus, by sex of the parent */
typedef struct { int dad, mom, sex, year, mt; uint8_t h[2][ML]; } Cat;
static Cat c[MAXC];
static int lines;                            /* unrelated cats so far in this colony; each gets its own pair of DNA labels */

static void genome(void) {
    double by_sex = 2 / (FEMALE_MAP + MALE_MAP);
    for (int k = 0; k < 19; k++) {
        if (k == 18) A0 = L;
        for (int j = 0; j < MB[k] / 5; j++, L++) {
            first[L] = j == 0;
            for (int sex = 0; sex < 2; sex++) {
                double m = 5 * CM[k] / MB[k] / 100 * (k == 18 ? 1 : (sex == FEMALE ? FEMALE_MAP : MALE_MAP) * by_sex);
                cross[sex][L] = .5 * (1 - exp(-2 * m));       /* Haldane */
            }
        }
    }
}
static void gamete(const Cat *p, uint8_t *o) {
    int k = 0;
    for (int i = 0; i < L; i++) {
        if (first[i]) k = ri(2); else if (u() < cross[p->sex][i]) k ^= 1;
        o[i] = p->h[k][i];
    }
}
static void born(int i, int d, int m, int y) {
    Cat *x = &c[i]; x->dad = d; x->mom = m; x->mt = c[m].mt; x->year = y; x->sex = ri(2);
    gamete(&c[m], x->h[0]); gamete(&c[d], x->h[1]);
    /* a father's X (kept in h[0]) goes whole to daughters; sons have no second X */
    for (int l = A0; l < L; l++) x->h[1][l] = x->sex == FEMALE ? c[d].h[0][l] : 255;
}
static void unrelated(int i, int sex, int year, double mt_match) {
    c[i].dad = c[i].mom = -1 - i; c[i].year = year; c[i].sex = sex;
    c[i].mt = u() < sqrt(mt_match) ? 0 : i + 1;      /* one common type, the rest rare: two cats match with chance mt_match */
    int k = 2 * lines++;                      /* at most 50 starting cats and 30 that join, so labels stay below 255 */
    for (int l = 0; l < L; l++) { c[i].h[0][l] = k; c[i].h[1][l] = l >= A0 && sex == MALE ? 255 : k + 1; }
}

enum { PC, FS, HSM, HSF, GP, FAU, HAU, OTHER, NREL };
static const char *NAME[NREL] = {"parent_child","full_sibling","half_sibling_same_mother","half_sibling_same_father",
                                 "grandparent_grandchild","full_aunt_uncle","half_aunt_uncle","other_relative"};
/* founders have made-up negative parent numbers, so check for those before looking a cat up */
static int full(int a, int b) { return a >= 0 && b >= 0 && c[a].dad >= 0 && c[a].dad == c[b].dad && c[a].mom == c[b].mom; }
static int half(int a, int b) { return a >= 0 && b >= 0 && c[a].dad >= 0 && c[b].dad >= 0 && !full(a, b) && (c[a].dad == c[b].dad || c[a].mom == c[b].mom); }
static int child(int k, int p) { return c[k].mom == p || c[k].dad == p; }
static int grandchild(int k, int g) { return (c[k].mom >= 0 && child(c[k].mom, g)) || (c[k].dad >= 0 && child(c[k].dad, g)); }
static int rel(int a, int b) {
    if (child(a, b) || child(b, a)) return PC;
    if (full(a, b)) return FS;
    if (c[a].mom == c[b].mom) return HSM;
    if (c[a].dad == c[b].dad) return HSF;
    if (grandchild(a, b) || grandchild(b, a)) return GP;
    if (full(a, c[b].mom) || full(a, c[b].dad) || full(b, c[a].mom) || full(b, c[a].dad)) return FAU;
    if (half(a, c[b].mom) || half(a, c[b].dad) || half(b, c[a].mom) || half(b, c[a].dad)) return HAU;
    return OTHER;
}

enum { NS = 18 };                            /* 12 fractions, X match, 5 segment counts */
static void measure(int v, int m, int s1, int s2, double *o) {
    int q[12] = {0}, seg[5] = {0}, was[5] = {0};
    for (int l = 0; l < A0; l++) {
        if (first[l]) memset(was, 0, sizeof was);
        int a = c[v].h[0][l], b = c[v].h[1][l], x = c[m].h[0][l], z = c[m].h[1][l], iv = a == b, im = x == z, sh;
        if (iv && im) sh = a == x ? 2 : 0;
        else if (iv) sh = a == x || a == z;
        else if (im) sh = a == x || b == x;
        else sh = (a == x || a == z) + (b == x || b == z);
        q[iv * 6 + im * 3 + sh]++;
        int now[5] = {sh == 0, sh > 0, sh == 2, iv, im};
        for (int k = 0; k < 5; k++) { seg[k] += now[k] && !was[k]; was[k] = now[k]; }
    }
    for (int k = 0; k < 12; k++) o[k] = q[k] / (double)A0;
    o[12] = -1;
    if (s1 != s2) {
        int f = s1 == FEMALE ? v : m, b = f == v ? m : v, xs = 0;
        for (int l = A0; l < L; l++) xs += c[b].h[0][l] == c[f].h[0][l] || c[b].h[0][l] == c[f].h[1][l];
        o[12] = xs / (double)(L - A0);
    }
    for (int k = 0; k < 5; k++) o[13 + k] = seg[k];
}
/* Hellinger distance on the 12 fractions, so rare but telling patterns count as well as common ones, plus the square roots
 * of the segment counts and the X match (one chromosome, so noisy: low weight). Weights were chosen by how often known
 * simulated pairs were classified correctly; see tests/check_simulation.py. */
static double distance(const double *a, const double *b) {
    double d = 0;
    for (int k = 0; k < 12; k++) { double e = sqrt(a[k]) - sqrt(b[k]); d += .5 * e * e; }
    if (b[13] >= 0) for (int k = 13; k < 18; k++) { double e = sqrt(a[k]) - sqrt(b[k]); d += .01 * e * e; }
    if (b[12] >= 0) d += .02 * (a[12] - b[12]) * (a[12] - b[12]);
    return sqrt(d);
}

/* keep the closest pairs for each target: a heap with the farthest on top */
typedef struct { float d; int r; } Hit;
static void keep(Hit *h, int *n, int cap, float d, int r) {
    int i;
    if (*n < cap) {
        for (i = (*n)++; i && h[(i - 1) / 2].d < d; i = (i - 1) / 2) h[i] = h[(i - 1) / 2];
    } else {
        if (d >= h[0].d) return;
        for (i = 0;;) {
            int k = 2 * i + 1;
            if (k >= cap) break;
            if (k + 1 < cap && h[k + 1].d > h[k].d) k++;
            if (h[k].d <= d) break;
            h[i] = h[k]; i = k;
        }
    }
    h[i] = (Hit){d, r};
}

/* read a setting and refuse anything else: ONE number (or ONE_WHOLE), or a range such as "2-5" (DECIMAL or WHOLE numbers) */
enum { ONE, ONE_WHOLE, DECIMAL, WHOLE };
static void range(const char *name, const char *text, double min, double max, int kind, double *r) {
    char *e; r[0] = r[1] = strtod(text, &e); int ok = e != text;
    if (ok && kind > ONE_WHOLE && *e == '-') { const char *p = e + 1; r[1] = strtod(p, &e); ok = e != p; }
    if (ok && !*e && r[0] >= min && r[1] <= max && r[0] <= r[1] && ((kind != WHOLE && kind != ONE_WHOLE) || (r[0] == floor(r[0]) && r[1] == floor(r[1])))) return;
    fprintf(stderr, "%s=%s is not valid: use %s from %g to %g%s\n", name, text, kind == WHOLE || kind == ONE_WHOLE ? "a whole number" : "a number", min, max,
            kind <= ONE_WHOLE ? "" : ", or a range of them, lowest first (for example 3-4)");
    exit(2);
}

int main(int ac, char **av) {
    if (ac < 9) { fprintf(stderr, "usage: see top of relationship_sim.c\n"); return 2; }
    int sample = strncmp(av[1], "sample:", 7) ? 0 : atoi(av[1] + 7), nt = 0;
    double (*T)[NS] = NULL;
    if (!sample) {
        FILE *f = fopen(av[1], "r"); char *line = NULL; size_t cap = 0;
        if (!f) { perror(av[1]); return 1; }
        while (getline(&line, &cap, f) > 0) {
            T = realloc(T, (nt + 1) * sizeof *T); char *p = line, *e; int k = 0;
            for (; k < NS; k++, p = e) { T[nt][k] = strtod(p, &e); if (e == p) break; }
            if (k < 12) { fprintf(stderr, "bad observed file\n"); return 1; }
            if (k < 13) T[nt][12] = -1;
            if (k < NS) T[nt][13] = -1;             /* no segment counts */
            nt++;
        }
        if (!nt) { fprintf(stderr, "empty observed file\n"); return 1; }
    }
    int s1 = av[2][0] == 'F', s2 = av[3][0] == 'F', g0 = atoi(av[6]), g1 = atoi(av[7]), mode = atoi(av[8]);
    int same_mt = ac > 9 ? atoi(av[9]) : 0; double secs = atof(av[5]), mm[2], mx[2], st[2], rm[2], lt[2], dr[2], yr[2], ma[2];
    range("MT_MATCH", ac > 10 ? av[10] : "0.012", 0, 1, ONE, mm);
    range("MIXED", ac > 11 ? av[11] : "0.8", 0, 1, ONE, mx);
    range("START_CATS", ac > 12 ? av[12] : "2-5", 2, 50, WHOLE, st);
    range("COLONY_SIZE", ac > 13 ? av[13] : "6-24", 3, 100, WHOLE, rm);
    range("LITTER_SIZE", ac > 14 ? av[14] : "1-4", .1, 10, DECIMAL, lt);
    range("DEATH_RATE", ac > 15 ? av[15] : "0.1", 0, .5, ONE, dr);
    range("YEARS_TO_SIMULATE", ac > 16 ? av[16] : "6-12", 2, 30, WHOLE, yr);
    range("MAX_AGE", ac > 17 ? av[17] : "10", 5, 25, ONE_WHOLE, ma);
    int gap = g0 > 0 ? g0 : g1 < 0 ? -g1 : 0;       /* kittens are born from year 1 on */
    if (yr[1] <= gap) { fprintf(stderr, "YEARS_TO_SIMULATE must go above %d, the age gap between your cats\n", gap); return 2; }
    if (rm[1] <= st[0]) { fprintf(stderr, "COLONY_SIZE must allow more cats than START_CATS, or no kittens can be born\n"); return 2; }
    if (mode < 0) {
        printf("Colony settings:");
        const char *name[] = {"START_CATS", "COLONY_SIZE", "LITTER_SIZE", "DEATH_RATE", "YEARS_TO_SIMULATE", "MAX_AGE", "MIXED", "MT_MATCH"}; double *r[] = {st, rm, lt, dr, yr, ma, mx, mm};
        for (int k = 0; k < 8; k++) { printf(" %s=%g", name[k], r[k][0]); if (r[k][0] != r[k][1]) printf("-%g", r[k][1]); }
        puts("");
        return 0;
    }
    double mt_match = mm[0], mixed = mx[0], death = dr[0]; int max_age = ma[0];
    s = atoll(av[4]) * 7919 + 12345; for (int i = 0; i < 50; i++) rn();
    genome();
    int cap = nt ? 60000 / nt : 1; if (cap < 3000) cap = 3000;
    Hit *hits = malloc(sizeof(Hit) * cap * (nt ? nt : 1)); int *nh = calloc(nt + 1, sizeof(int));
    long tot[NREL] = {0}, eligible = 0; int printed = 0; time_t t0 = time(0);
    while (sample ? printed < sample : time(0) - t0 < secs) {
        int nf = st[0] + ri(st[1] - st[0] + 1), n = 0, yrs = yr[0] + ri(yr[1] - yr[0] + 1), room = rm[0] + ri(rm[1] - rm[0] + 1), boss = -1;
        double litter = lt[0] + u() * (lt[1] - lt[0]), two = mixed > 0 ? u() * mixed : 0;
        char alive[MAXC]; memset(alive, 1, sizeof alive); lines = 0;
        for (; n < nf; n++) unrelated(n, n < 2 ? n : ri(2), 0, mt_match);
        for (int y = 1; y <= yrs; y++) {
            int M[MAXC], F[MAXC], nm = 0, nfm = 0, pop = 0;
            if (mode == 3 && n < MAXC - 1 && u() < .3) unrelated(n++, MALE, y - 2, mt_match);
            for (int i = 0, n0 = n; i < n0; i++) {
                if (alive[i] && (y - c[i].year >= max_age || u() < death)) alive[i] = 0;
                if (!alive[i]) continue;
                pop++; if (y - c[i].year < 1) continue;
                if (c[i].sex == FEMALE) F[nfm++] = i; else M[nm++] = i;
            }
            if (!nm || !nfm) break;
            if (mode != 2 || boss < 0 || !alive[boss]) boss = M[ri(nm)];
            for (int f = 0; f < nfm; f++) {
                int d = mode == 1 || mode == 2 ? boss : M[ri(nm)], ok[MAXC], nok = 0, d2;
                if (mode == 4) {
                    for (int i = 0; i < nm; i++) if (rel(M[i], F[f]) > HSF) ok[nok++] = M[i];
                    if (nok) d = ok[ri(nok)];
                }
                d2 = d;
                if (two > 0 && u() < two) {              /* a second father, if there is another suitable male */
                    const int *from = nok ? ok : M; int k = nok ? nok : nm;
                    if (k > 1) while (d2 == d) d2 = from[ri(k)];
                }
                for (int k = (int)(litter + u()); k > 0 && pop < room && n < MAXC - 1; k--, pop++) born(n++, d2 != d && ri(2) ? d2 : d, F[f], y);
            }
        }
        for (int v = 0; v < n; v++) {
            if (c[v].sex != s1 || c[v].dad < 0) continue;
            for (int m = 0; m < n; m++) {
                int g = c[m].year - c[v].year;
                if (m == v || c[m].sex != s2 || c[m].dad < 0 || g < g0 || g > g1) continue;
                if (sample && u() > .002) continue;
                int r = rel(v, m); double o[NS];
                tot[r]++;
                if (same_mt && c[v].mt != c[m].mt) continue;
                eligible++; measure(v, m, s1, s2, o);
                if (sample) {
                    if (printed++ < sample) { printf("%s", NAME[r]); for (int k = 0; k < NS; k++) printf(" %.4f", o[k]); puts(""); }
                } else for (int t = 0; t < nt; t++) keep(hits + (long)t * cap, &nh[t], cap, distance(o, T[t]), r);
            }
        }
    }
    if (sample) return 0;
    for (int t = 0; t < nt; t++) for (int i = 0; i < nh[t]; i++) printf("PAIR %d %.5f %s\n", t, hits[(long)t * cap + i].d, NAME[hits[(long)t * cap + i].r]);
    for (int k = 0; k < NREL; k++) printf("TOTAL %s %ld\n", NAME[k], tot[k]);
    printf("ELIGIBLE %ld\n", eligible);
}
