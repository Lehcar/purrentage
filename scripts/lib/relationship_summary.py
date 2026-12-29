"""Summarise relationship_sim output: relationship_summary.py LABEL files...
Keeps the simulated pairs closest to the real cats, weighting closer ones more. Two sizes are shown: if they disagree much,
treat the odds as shaky."""
import sys
from collections import Counter

KEEP = (.0002, .001)      # share of eligible pairs to keep; the first did best in tests/check_simulation.py

def load(files):
    total, eligible, pairs = Counter(), 0, {}
    for f in files:
        for l in open(f):
            w = l.split()
            if w[0] == "PAIR": pairs.setdefault(int(w[1]), []).append((float(w[2]), w[3]))
            elif w[0] == "TOTAL": total[w[1]] += int(w[2])
            elif w[0] == "ELIGIBLE": eligible += int(w[1])
    return total, eligible, {t: sorted(p) for t, p in pairs.items()}

def closest(pairs, eligible, share):
    """weighted relationship counts among the closest pairs, how many there were, and the largest distance"""
    best = pairs[:max(200, round(share * eligible))]
    if not best: return Counter(), 0, 0
    far, c = best[-1][0], Counter()
    for d, r in best: c[r] += 1 - (d / (far * 1.000001 + 1e-9)) ** 2
    return c, len(best), far

if __name__ == "__main__":
    total, eligible, pairs = load(sys.argv[2:]); N = sum(total.values())
    print(f"\n== {sys.argv[1]}: {N:,} simulated pairs, {eligible:,} compared")
    for share in KEEP:
        c, n, far = closest(pairs.get(0, []), eligible, share); z = sum(c.values())
        if not z: print(f" closest {share:.2%}: no pairs"); continue
        like = {r: c[r] / total[r] for r in total if total[r]}; lz = sum(like.values())
        print(f" closest {share:.2%}: {n} pairs, distance up to {far:.3f}")
        for r in total:
            print(f"   {r:26} before DNA {total[r]/N:6.1%} | after DNA {c[r]/z:6.1%} | if all equally likely beforehand {like.get(r, 0)/lz:6.1%}")
