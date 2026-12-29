"""Estimate how two cats are related from the output of extract_snps.

Usage: python3 relatedness.py DIR_WITH_TSVS   (cat names come from cats.json)

Kinship is the KING-robust between-family estimator (Manichaikul et al. 2010).
Expected: ~0.25 parent/child or full siblings, ~0.125 half siblings, ~0 unrelated.
Opposite homozygotes (0 vs 2 copies) separate parent/child (almost none anywhere)
from full siblings (none in ~75% of the genome, common in the rest).
"""
import os
import sys
from collections import Counter, defaultdict

import config

NAMES = dict(enumerate(config.CHROMS, 1))
X = 19
MIN_GQ = 40
WINDOW = 1_000_000
MIN_SITES = 200          # per window


def load(folder, chrom):
    with open(f"{folder}/{chrom}.tsv") as fh:
        for line in fh:
            yield tuple(map(int, line.split("\t")))


def median(xs):
    if not xs:
        raise ValueError("Cannot compute median of empty depth list.")
    s = sorted(xs)
    m = len(s) // 2
    return s[m] if len(s) % 2 else (s[m - 1] + s[m]) / 2


def autosomal_medians(folder):
    """Median depth across autosomes, computed as the median of per-chromosome medians."""
    m1, m2 = [], []
    for chrom in range(1, X):
        d1, d2 = [], []
        for s in load(folder, chrom):
            d1.append(s[6]); d2.append(s[7])
        if d1:
            m1.append(median(d1)); m2.append(median(d2))
    return median(m1), median(m2)


def reads_agree(gt, ref, alt):
    """Do the read counts support the genotype call?"""
    if ref + alt == 0:
        return False
    frac = alt / (ref + alt)
    return (frac <= .05, .25 <= frac <= .75, frac >= .95)[gt]


def passes(site, med1, med2, is_x):
    _, _, g1, g2, q1, q2, d1, d2, r1, a1, r2, a2 = site
    if min(q1, q2) < MIN_GQ:
        return False
    if is_x:             # males have half depth on X
        if min(d1, d2) < 6:
            return False
    elif not (.5 * med1 <= d1 <= 1.6 * med1 and .5 * med2 <= d2 <= 1.6 * med2):
        return False
    return reads_agree(g1, r1, a1) and reads_agree(g2, r2, a2)


def stats(c):
    het1 = sum(c[1, j] for j in range(3))
    het2 = sum(c[j, 1] for j in range(3))
    both = c[1, 1]
    opp = c[0, 2] + c[2, 0]
    low = min(het1, het2)
    kin = ((both - 2 * opp) / (2 * low) + .5 - (het1 + het2) / (4 * low)) if low else float("nan")
    return het1, het2, both, opp, kin


def main():
    folder = sys.argv[1]
    n1, n2 = config.NAMES
    opp_sex = sorted(config.SEX.values()) == ["F", "M"]
    med1, med2 = autosomal_medians(folder)
    print(f"median depth: {n1} {med1:g}x, {n2} {med2:g}x\n")
    with open(f"{folder}/medians.txt", "w") as out:
        print(med1, med2, file=out)

    row = "{:>5} {:>9} {:>9} {:>9} {:>9} {:>9} {:>8}"
    print(row.format("chr", "sites", "het_1", "het_2", "both_het", "opp_hom", "kinship"))
    total, windows, loose = Counter(), [], Counter()
    for chrom, name in NAMES.items():
        c, w = Counter(), defaultdict(Counter)
        for s in load(folder, chrom):
            if chrom != X and min(s[4], s[5]) >= 20:
                loose[abs(s[2] - s[3])] += 1
            if passes(s, med1, med2, chrom == X):
                c[s[2], s[3]] += 1
                w[s[1] // WINDOW][s[2], s[3]] += 1
        h1, h2, both, opp, kin = stats(c)
        kin_str = "n/a" if chrom == X and opp_sex else f"{kin:.3f}"
        print(row.format(name, sum(c.values()), h1, h2, both, opp, kin_str))
        if chrom != X:
            total += c
            windows += [(name, i, w[i]) for i in sorted(w)]
    h1, h2, both, opp, kin = stats(total)
    n = sum(total.values())
    print(row.format("AUTO", n, h1, h2, both, opp, f"{kin:.3f}"))
    print(f"\n(het_1 = {n1}, het_2 = {n2}; AUTO = all autosomes, X excluded)")
    if n:
        print(f"opposite homozygotes: {100 * opp / n:.2f}% of autosomal sites")

    callable_ = 0
    for chrom in range(1, X):
        err = f"{folder}/{chrom}.err"
        if os.path.exists(err):
            for line in open(err):
                w = line.split()
                if w[:1] == ["callable"] and w[1] != str(X):
                    callable_ += int(w[2])
    if callable_:
        differ = loose[1] + loose[2]
        if differ:
            print(f"overall similarity: genotypes identical at {100 * (1 - differ / callable_):.2f}% of "
                  f"{callable_:,} readable autosomal bases (1 difference per {callable_ / differ:.0f}); "
                  f"{100 * loose[2] / differ:.1f}% of differences share no letter")
        else:
            print(f"overall similarity: genotypes identical at 100.00% of {callable_:,} readable autosomal bases (no differences)")

    hist, used, low1, low2 = Counter(), 0, 0, 0
    with open(f"{folder}/windows.tsv", "w") as out:
        for name, i, c in windows:
            t = sum(c.values())
            if t < MIN_SITES:
                continue
            used += 1
            a, b, _, o, _ = stats(c)
            hist[min(int(100 * o / t), 15)] += 1
            low1 += a / t < .05
            low2 += b / t < .05
            print(name, i, t, f"{o/t:.4f}", f"{a/t:.4f}", f"{b/t:.4f}", sep="\t", file=out)
    print(f"\n1 Mb windows by % opposite homozygotes ({used} windows):")
    if used:
        for k in range(16):
            print(f"  {k:>2}{'+' if k == 15 else ' '}% {hist[k]:>5} {'#' * round(200 * hist[k] / used)}")
    print(f"windows with almost no het sites: {n1} {low1}, {n2} {low2}")


main()
