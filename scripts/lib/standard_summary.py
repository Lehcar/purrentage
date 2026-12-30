"""How one cat differs from the standard genome (Fca126), how inbred it is, whether it is closely related to the reference cat,
and which published variants its aligned reads show. Usage: standard_summary.py CAT SEX CAT_DIR genomic.fa BAM variants.json"""
import glob, json, re, subprocess, sys
from collections import Counter, defaultdict
CAT, SEX, D, FA, BAM, PANEL = sys.argv[1:7]
NAMES = "A1 A2 A3 B1 B2 B3 B4 C1 C2 D1 D2 D3 D4 E1 E2 E3 F1 F2 X".split(); CH = {f"NC_0{58368 + i}.1": n for i, n in enumerate(NAMES)}
W = defaultdict(lambda: [0] * 6)          # per 1 Mb: length, total depth, readable, two-copy SNPs, one-copy SNPs, two-copy SNPs with a simple change
for f in glob.glob(D + "/depth/*.txt"):
    for l in open(f):
        c, b, n, d, k, _ = l.split(); w = W[c, int(b) // 10]; w[0] += int(n); w[1] += int(d); w[2] += int(k)
N = Counter()
for l in open(D + "/differences.tsv"):
    c, p, r, a, gt = l.split("\t")[:5]; g = gt.split("/"); al = [r] + a.split(","); het = g[0] != g[1]
    snp = len(r) == 1 and all(len(al[int(i)]) == 1 for i in g); x = CH[c] == "X"
    N[x, "snp" if snp else "indel", het] += 1
    if snp: w = W[c, (int(p) - 1) // 1000000]; w[4 if het else 3] += 1
AU = {k: v for k, v in W.items() if CH[k[0]] != "X"}; tot = lambda i, d=AU: sum(v[i] for v in d.values())
if not tot(2): sys.exit("No readable positions were found in the aligned reads.")
snps = {h: N[False, "snp", h] + N[True, "snp", h] for h in (False, True)}

print(f"{CAT} COMPARED WITH THE STANDARD CAT GENOME (Fca126, NCBI GCF_018350175.1)")
print("This is a research-style check, not a veterinary test. The reference is one female cat: a yardstick, not a healthy ideal.")
print("\nHOW DIFFERENT")
print(f"  Reads per spot: {tot(1) / tot(0):.0f} on average; {tot(2) / tot(0):.1%} of the non-sex chromosomes readable")
print(f"  Single-letter differences: {sum(snps.values()):,} (two copies {snps[False]:,}, one copy {snps[True]:,}); small insertions and deletions: {sum(v for k, v in N.items() if k[1] == 'indel'):,}")
a = N[False, "snp", False] + N[False, "snp", True]; print(f"  About 1 letter in {tot(2) / max(a, 1):.0f} differs (non-sex chromosomes)")

ok = {k: v for k, v in AU.items() if v[2] >= 3e5}
def runs(test):
    out = []
    for c in CH:
        cur = 0
        for w in sorted(w for cc, w in ok if cc == c) + [None]:
            if w is not None and test(ok[c, w]): cur += 1
            elif cur: out.append((cur, CH[c])); cur = 0
    return sorted(out, reverse=True)
r = runs(lambda v: v[4] / v[2] < 3e-4); f = sum(n for n, _ in r) / len(ok)
print("\nINBREEDING\n  Both copies are the same across %.1f%% of the non-sex chromosomes" % (100 * f))
print("  Longest stretches: " + (", ".join(f"{c} {n} Mb" for n, c in r[:5]) or "none"))
print("  For scale: the kitten of a brother and sister averages 25%, and of first cousins 6%")

# a relative carries long stretches with no two-copy differences from the one set of chromosomes in the reference
print("\nRELATED TO THE REFERENCE CAT?"); R = [runs(lambda v, t=t: v[3] / v[2] < t) for t in (5e-5, 1e-4, 2e-4)]; s = [sum(n for n, _ in x) / len(ok) for x in R]; long = R[1][0][0] if R[1] else 0; big = sum(n for n, _ in R[1] if n >= 10) / len(ok)
print(f"  Looks shared: {min(s):.1%} to {max(s):.1%} of the genome; longest stretch about {long} Mb")
print("  " + ("Possible close relative: look at the long stretches" if big > .03 or max(s) > .1 else "Not closely related (parent, sibling, half sibling, aunt, uncle or first cousin)"))
print("  For scale: parent or full sibling about 50% or more, half sibling 25%, first cousin 12%, in stretches of tens of Mb")

# published variants that have a position on this genome
full = {l.split("\t")[0].split(".")[0]: l.split("\t")[0] for l in open(FA + ".fai")}; rows, bed, skipped = [], set(), 0
for v in json.load(open(PANEL)):
    if "Fca126" not in v["asm"]: continue
    c = full.get(v["g"].split(":")[0].split(".")[0]); parts = [p for p in v["parts"] if p[0] != "pos"]
    if not c or c not in CH or not parts: skipped += 1; continue
    for p in parts: rows.append((v, c, p, int(p[1]))); bed.update((c, q) for q in range(max(1, int(p[1]) - 25), int(p[1]) + 26))
open(D + "/published.bed", "w").write("".join(f"{c}\t{q - 1}\t{q}\n" for c, q in sorted(bed)))
o = subprocess.run(["samtools", "mpileup", "-B", "-d", "500", "-q", "20", "-Q", "20", "-l", D + "/published.bed", "-f", FA, BAM], capture_output=True, text=True, check=True).stdout if bed else ""
P = {}
for l in o.splitlines():
    f = l.split("\t"); s = re.sub(r"\^.", "", f[4]).replace("$", ""); c, ind, i = Counter(), Counter(), 0
    while i < len(s):
        if s[i] in "+-":
            m = re.match(r"\d+", s[i+1:]).group(); ind[int(s[i] + m)] += 1; i += 1 + len(m) + int(m); continue
        ch = f[2].upper() if s[i] in ".," else s[i].upper()
        if ch in "ACGT*": c[ch] += 1
        i += 1
    P[f[0], int(f[1])] = c, ind
status = defaultdict(list)
for v, c, p, pos in rows:
    b = P.get((c, pos), (Counter(), 0))[0]; n = sum(b.values()); reads = " ".join(f"{k}{m}" for k, m in b.most_common())
    if n < 8: status["low"].append(f"{v['gene']} - {v['pheno']} ({n} reads)"); continue
    if p[0] == "sub":
        x = b[p[3]] / n; copies = 2 if x > .85 else 1
        status["found" if x > .15 else "clear"].append(f"{v['gene']} {v['c'] or v['g']} - {v['pheno']}: " + ("on his only X" if SEX == "M" and CH[c] == "X" else f"{copies} cop{'y' if copies == 1 else 'ies'}") + f" (reads {reads})")
    else:
        near = [(k, m) for q in range(pos - 25, pos + 26) for k, m in P.get((c, q), (0, Counter()))[1].items() if m >= 3 and m > .12 * max(1, sum(P[c, q][0].values()))]
        status["check" if near else "clear"].append(f"{v['gene']} {v['c'] or v['g'][:40]} - {v['pheno']}: insertion or deletion nearby, compare with the published change (sizes {', '.join(sorted({f'{k:+d}' for k, _ in near}))})")
print(f"\nPUBLISHED VARIANTS WITH A POSITION ON THIS GENOME\n  {len(rows)} checked: {len(status['clear'])} clear, {len(status['found'])} found, {len(status['check'])} to look at, {len(status['low'])} with too few reads" + (f"; {skipped} could not be placed" if skipped else ""))
print("  Large deletions are not measured here, and versions the reference cat itself carries may not be listed. Step 2 is more thorough.")
for t, k in (("Found", "found"), ("To look at", "check"), ("Too few reads", "low")):
    for x in sorted(status[k]): print(f"  {t}: {x}")
