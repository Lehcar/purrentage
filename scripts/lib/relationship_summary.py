"""Summarise relationship_sim output: relationship_summary.py LABEL files..."""
import sys
from collections import Counter
tot, pts = Counter(), []
for f in sys.argv[2:]:
    for l in open(f):
        w = l.split()
        if w[0] == "TOTAL": tot[w[1]] += int(w[2])
        else: pts.append((float(w[0]), w[1]))
pts.sort(); N = sum(tot.values())
print(f"\n== {sys.argv[1]}: {N:,} simulated pairs")
for cut in (.10, .12, .15):
    c = Counter(r for d, r in pts if d <= cut); n = sum(c.values())
    if not n: print(f" distance<={cut:.2f}: no matches"); continue
    lk = {r: c[r]/tot[r] for r in tot if tot[r]}; z = sum(lk.values())
    print(f" distance<={cut:.2f}: {n} matching pairs")
    for r in tot: print(f"   {r:26} before DNA {tot[r]/N:6.1%} | after DNA {c[r]/n:6.1%} (n={c[r]}) | if all equally likely beforehand {lk.get(r,0)/z:6.1%}")
