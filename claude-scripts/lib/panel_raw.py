"""Re-check every panel position in the raw reads.
Usage: panel_raw.py PANEL.json BAM_DIR   (BAM_DIR has CAT.bam aligned to felCat9; adds "raw" results to PANEL.json)"""
import json, os, re, subprocess, sys
import config
J, D = sys.argv[1:3]; rows = json.load(open(J)); ref = os.path.join(config.REF, "felCat9.fa")
bed = os.path.join(D, "positions.bed")
open(bed, "w").write("".join(f"chr{r['chrom']}\t{max(0, r['pos'] - 21)}\t{r['pos'] + 20}\n" for r in rows if "pos" in r))

def pile(cat):
    o = subprocess.run(["samtools", "mpileup", "-B", "-d", "5000", "-q", "20", "-Q", "20", "-l", bed, "-f", ref, f"{D}/{cat}.bam"],
                       capture_output=True, text=True, check=True).stdout
    out = {}
    for l in o.splitlines():
        f = l.split("\t"); s = re.sub(r"\^.", "", f[4]).replace("$", ""); c, ind, i = {}, {}, 0
        while i < len(s):
            if s[i] in "+-":
                m = re.match(r"\d+", s[i+1:]).group(); k = int(s[i] + m); ind[k] = ind.get(k, 0) + 1; i += 1 + len(m) + int(m); continue
            ch = f[2].upper() if s[i] in ".," else s[i].upper()
            if ch in "ACGT*": c[ch] = c.get(ch, 0) + 1
            i += 1
        out[f[0][3:], int(f[1])] = c, ind
    return out

for cat in config.NAMES:
    pl = pile(cat)
    for r in rows:
        if "pos" not in r: continue
        at = lambda q: pl.get((r["chrom"], q), ({}, {}))
        c = at(r["pos"])[0]; n = sum(c.values()); res = dict(depth=n, reads=" ".join(f"{b}{m}" for b, m in sorted(c.items(), key=lambda x: -x[1])))
        if r["type"] == "sub":
            a = c.get(r["alt"], 0)
            st = ("UNTESTED", 0) if n < 8 else ("FOUND", 2) if a/n > .85 else ("FOUND", 1) if a/n > .2 else ("CLEAR", 0) if a <= max(1, .05*n) else ("REVIEW", 0)
        else:
            hit, other = 0, False
            for q in range(r["pos"] - 20, r["pos"] + 21):
                b, ind = at(q); d = max(sum(b.values()), 1)
                for size, m in ind.items():
                    if m >= 3 and m > .12*d:
                        if size == r["size"]: hit = max(hit, m/d)
                        else: other = True
            st = ("UNTESTED", 0) if n < 8 else ("FOUND", 2 if hit > .8 else 1) if hit > .2 else ("REVIEW", 0) if hit or other or r["note"] else ("CLEAR", 0)
        r.setdefault("raw", {})[cat] = dict(res, status=st[0], copies=st[1])
json.dump(rows, open(J, "w"), indent=1)
