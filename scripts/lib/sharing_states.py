"""Classify each 1 Mb window by how many haplotypes the cats share, allowing for
inbreeding (which biases KING kinship). Usage: sharing_states.py DIR   (run relatedness.py first)
Also writes DIR/observed.txt, the sharing pattern used by relationship_sim.
Direct kinship = chance that a random allele from each cat matches by descent:
  both inbred & same 1; one inbred, shared 1/2; neither, share both 1/2;
  neither, share one 1/4; share none 0.
"""
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
import config
D = sys.argv[1]
n1, n2 = config.NAMES
NAMES = config.CHROMS
m1, m2 = map(float, open(f"{D}/medians.txt").read().split())

def ok(g, r, a):
    t = r + a
    if not t: return False
    f = a / t
    return (f <= .05, .25 <= f <= .75, f >= .95)[g]

def chrom(ch):
    w = defaultdict(Counter); dep = [[], []]
    for l in open(f"{D}/{ch}.tsv"):
        _, p, a, b, qa, qb, da, db, ra, aa, rb, ab = map(int, l.split("\t"))
        dep[0].append(da); dep[1].append(db)
        if qa < 40 or qb < 40 or not ok(a, ra, aa) or not ok(b, rb, ab): continue
        if ch < 19 and not (.5*m1 <= da <= 1.6*m1 and .5*m2 <= db <= 1.6*m2): continue
        w[p // 1_000_000][a, b] += 1
    return ch, w, [sorted(d)[len(d)//2] if d else 0 for d in dep]

def x_sharing():
    """Fraction of 1 Mb X windows where the male's single X matches one of the female's (None unless one of each sex)."""
    if sorted(config.SEX.values()) != ["F", "M"]: return None
    male = 0 if config.SEX[n1] == "M" else 1; fem = 1 - male
    mf = (m1, m2)[fem]
    rows = [tuple(map(int, l.split("\t"))) for l in open(f"{D}/19.tsv")]
    if not rows: return None
    md = sorted(r[6 + male] for r in rows)[len(rows) // 2]
    n, opp = Counter(), Counter()
    for r in rows:
        g, d, df = r[2:4], r[6 + male], r[6 + fem]
        ref, alt = r[8 + 2*male:10 + 2*male]
        rf, af = r[8 + 2*fem:10 + 2*fem]
        if min(r[4:6]) < 40 or d < 6 or d >= 1.5 * md or g[male] == 1: continue
        if not (.5 * mf <= df <= 1.6 * mf) or not ok(g[fem], rf, af): continue
        if not ref + alt or .05 <= alt / (ref + alt) <= .95: continue
        w = r[1] // 1_000_000; n[w] += 1; opp[w] += abs(g[0] - g[1]) == 2
    use = [w for w in n if n[w] >= 50]
    return sum(opp[w] / n[w] <= .02 for w in use) / len(use) if use else None

def classify(c, opp_cut, roh_cut, same_cut):
    t = sum(c.values())
    if t < 200: return None
    h1 = sum(c[1, j] for j in range(3)) / t; h2 = sum(c[j, 1] for j in range(3)) / t
    opp = (c[0, 2] + c[2, 0]) / t; same = (c[1, 1] + c[2, 2]) / t
    r1, r2 = h1 < roh_cut, h2 < roh_cut
    if opp > opp_cut: s = 0
    elif same > same_cut: s = 2
    else: s = 1
    if r1 and r2 and s == 1: s = 0          # both inbred: match or not
    elif r1 != r2 and s == 2: s = 1         # one inbred, one not: at most 1 shared haplotype
    return r1, r2, s

def kin(k):
    r1, r2, s = k
    if s == 0: return 0
    if r1 and r2: return 1
    if r1 or r2: return .5
    return .5 if s == 2 else .25

if __name__ == "__main__":
    with Pool() as p: res = sorted(p.map(chrom, range(1, 20), chunksize=1))
    auto = [(ch, i, w[i]) for ch, w, _ in res if ch < 19 for i in sorted(w)]
    print("median depth by chromosome", n1, n2, [(NAMES[c-1], *d) for c, _, d in res])
    x = sum(res[18][1].values(), Counter()); xt = sum(x.values())
    if xt: print(f"X het fraction {n1}={sum(x[1, j] for j in range(3))/xt:.4f} {n2}={sum(x[j, 1] for j in range(3))/xt:.4f}")
    xs = x_sharing()
    if xs is not None: print(f"X: the male's X matches one of the female's in {xs:.0%} of windows")
    st0 = Counter(filter(None, (classify(c, .01, .05, .95) for _, _, c in auto))); n0 = sum(st0.values())
    if not n0: sys.exit("No autosomal 1 Mb windows passed filtering.")
    with open(f"{D}/observed.txt", "w") as out:
        print(*(f"{st0[bool(i), bool(j), k] / n0:.4f}" for i in (0, 1) for j in (0, 1) for k in (0, 1, 2)),
              -1 if xs is None else f"{xs:.4f}", file=out)
    for cuts in ((.01, .05, .95), (.005, .05, .9), (.02, .1, .9)):
        st = st0 if cuts == (.01, .05, .95) else Counter(filter(None, (classify(c, *cuts) for _, _, c in auto)))
        n = sum(st.values())
        print(f"\ncutoffs opp>{cuts[0]} roh<{cuts[1]} same>{cuts[2]}: windows {n}")
        if not n: continue
        for k, v in sorted(st.items()):
            print(f"  {n1} inbred={k[0]!s:5} {n2} inbred={k[1]!s:5} haplotypes shared={k[2]}: {v:5} {v/n:.1%}")
        print(f"  share none {sum(v for k,v in st.items() if k[2]==0)/n:.1%}; kinship {sum(v*kin(k) for k,v in st.items())/n:.3f}; "
              f"inbred {n1} {sum(v for k,v in st.items() if k[0])/n:.1%} {n2} {sum(v for k,v in st.items() if k[1])/n:.1%}")
    print("\nper-chromosome string: 0/1/2 haplotypes shared per Mb (lower-case o = none, both inbred)")
    for ch in range(1, 19):
        s = ""
        for c, _, w in auto:
            if c == ch:
                k = classify(w, .01, .05, .95)
                s += "." if k is None else ("o" if k[0] and k[1] and k[2] == 0 else str(k[2]))
        print(NAMES[ch-1], s)
