"""Genotype both cats at the published variants, using the gVCFs.
Usage: panel_genotype.py PANEL_DIR OUT.json
PANEL_DIR has variants.json and flanks.fa (disease_flanks.py) and flanks.paf (minimap2 -c -x sr against felCat9).
Status: CLEAR needs depth >= 8 and genotype quality >= 20; FOUND has "copies"; REVIEW = something nearby that
does not match the published change exactly; UNTESTED = data too weak, or the position could not be placed."""
import csv, json, os, re, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import config, gene_check as gc
rc, F = gc.rc, 150
TRAIT = re.compile(r"coat|hair(?!less)|hairless|tabby|ticked|blood group|TYPING PANEL|sunshine|copper|glitter|"
                   r"blue eye|eyes|pink-eye|tail|bobtail|munchkin|brachyceph|feet white|albinism|mocha|"
                   r"chocolate|cinnamon|sweet taste|acetaminophen|unknown significance", re.I)
HEALTH = re.compile(r"hypotrich|hair shaft dysplasia", re.I)

def load_paf(path):
    P = defaultdict(list)
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        P[f[0]].append(dict(ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], t=f[5], ts=int(f[7]), m=int(f[9]),
                            cg=next(x[5:] for x in f if x.startswith("cg:Z:"))))
    return P

def lift(a, q):
    """0-based offset in the flank -> 1-based felCat9 position"""
    x = q if a["st"] == "+" else a["ql"] - 1 - q
    qi, t = (a["qs"] if a["st"] == "+" else a["ql"] - a["qe"]), a["ts"]
    for n, o in re.findall(r"(\d+)([MIDNX=])", a["cg"]):
        n = int(n)
        if o in "MX=":
            if qi <= x < qi + n: return t + x - qi + 1
            qi += n; t += n
        elif o == "I":
            if qi <= x < qi + n: return None
            qi += n
        else: t += n

def carried_by_reference(a, size):
    """True if felCat9 already differs from OMIA's reference cat by the published length change, next to the variant"""
    q = 0; x = F - a["qs"] if a["st"] == "+" else a["qe"] - 1 - F
    for n, o in re.findall(r"(\d+)([MIDNX=])", a["cg"]):
        n = int(n)
        if o in "ID" and abs(q - x) <= 25 and size == (n if o == "D" else -n): return True   # D: felCat9 has extra bases
        if o != "D" and o != "N": q += n
    return False

def strands():
    import gzip
    S = {}
    for l in gzip.open(gc.GTF, "rt"):
        if l.startswith("#"): continue
        f = l.split("\t", 8)
        if len(f) < 9: continue
        m = re.search(r'gene_name "([^"]+)"', f[8])
        if m: S[m.group(1)] = f[6]
    return S

def length_change(p):
    """bases gained (+) or lost (-); None if not a simple indel"""
    if p[0] == "pos": return None
    if p[0] == "ins": return len(p[3])
    n = int(p[2] or p[1]) - int(p[1]) + 1
    return {"del": -n, "dup": n}.get(p[0]) if p[0] != "di" else ((len(p[3]) if len(p) > 3 else 2) - n)

def place(v, n, P, S):
    """felCat9 position and plus-strand alleles of one part of a published variant"""
    p = v["parts"][n]
    row = dict(id=v["id"], gene=v["gene"], pheno=v["pheno"], change=v["c"].split(":")[-1].strip() or v["g"].split(":")[-1],
               chrom=v["chrom"], kind="trait" if TRAIT.search(v["pheno"]) and not HEALTH.search(v["pheno"]) else "health", note="")
    al = [a for a in P.get(f"{v['id']}_{n}", []) if a["t"] == "chr" + v["chrom"]]
    if not al: row["note"] = "could not be placed on felCat9"; return row
    a = max(al, key=lambda a: a["m"]); pos = lift(a, F)
    if pos is None: pos, row["note"] = lift(a, F - 1), "position absent from felCat9"
    if pos is None: return row
    row["pos"] = pos
    if p[0] == "sub":
        r, t, have = p[2], p[3], v["ref"][str(n)]
        if have != r and have == rc(r): r, t = rc(r), rc(t)
        m = re.search(r"c\.\s*[\d+*-]+\s*([ACGT])>([ACGT])$", v["c"])
        if m and v["gene"] in S:       # OMIA's reference cat sometimes carries the variant, so the change is listed backwards
            cr, ct = m.groups() if S[v["gene"]] == "+" else map(rc, m.groups())
            if (cr, ct) == (t, r): r, t = t, r
        if a["st"] == "-": r, t = rc(r), rc(t)
        row.update(type="sub", ref=r, alt=t)
    else:
        size = length_change(p); row.update(type="indel", size=size)
        if size and carried_by_reference(a, size): row["note"] = "felCat9 itself may carry this change"
    return row

def genotype(row, base):
    """add gVCF result for each cat; base = felCat9 base at the position"""
    row["gvcf"] = {}
    for cat in config.NAMES:
        if "pos" not in row: row["gvcf"][cat] = dict(status="UNTESTED"); continue
        pos = row["pos"]; recs = list(gc.records(cat, row["chrom"], max(1, pos - 25), pos + 25))
        here = [x for x in recs if x["pos"] <= pos <= x["end"]]
        best = max(here, key=lambda x: x["dp"]) if here else dict(dp=0, gq=0)
        called = [z for z in recs if z["alts"][0] != "<NON_REF>"]
        alleles = lambda z: [z["ref"]] + z["alts"]
        if row["type"] == "sub":
            y = [z for z in here if z in called]; g = [base, base]
            if y:
                z = y[0]; al, off = alleles(z), pos - z["pos"]; best = z
                g = [(al[int(i)][off] if len(al[int(i)]) == len(z["ref"]) and al[int(i)] not in ("*", "<NON_REF>") else "?") if i != "." else "?" for i in z["gt"]]
            n = g.count(row["alt"]); ok = best["dp"] >= 8 and best["gq"] >= 20 and base in (row["ref"], row["alt"])
            r = dict(status="UNTESTED" if not ok or "?" in g else "FOUND" if n else "CLEAR", copies=n)
        else:
            diffs = [len(alleles(z)[int(i)]) - len(z["ref"]) for z in called if len({*z["gt"]} - {"0", "."}) and z["gq"] >= 20
                     for i in z["gt"] if i not in "0." and alleles(z)[int(i)] not in ("<NON_REF>", "*")]
            n = min(2, diffs.count(row["size"])) if row["size"] else 0
            other = any(d for d in diffs if d != row["size"]) or (not row["size"] and diffs)
            ok = best["dp"] >= 8 and best["gq"] >= 20
            r = dict(status="FOUND" if n else "REVIEW" if other or (ok and row["note"]) else "CLEAR" if ok else "UNTESTED", copies=n)
        row["gvcf"][cat] = dict(r, depth=best["dp"], quality=best["gq"])
    return row

if __name__ == "__main__":
    D, O = sys.argv[1:3]
    V, P, S = json.load(open(D + "/variants.json")), load_paf(D + "/flanks.paf"), strands()
    rows = []
    for v in V:
        got = [n for n in range(len(v["parts"])) if v.get("ref", {}).get(str(n)) is not None]
        rows += [place(v, n, P, S) for n in got] or [dict(id=v["id"], gene=v["gene"], pheno=v["pheno"], change=v["c"].split(":")[-1] or v["g"],
                 chrom=v["chrom"], kind="trait" if TRAIT.search(v["pheno"]) and not HEALTH.search(v["pheno"]) else "health",
                 note="too large, or no exact position published")]
    known = {(r["chrom"], r.get("pos")) for r in rows}
    with open(os.path.join(config.LIB, "panel_extra.tsv")) as f:
        for x in csv.DictReader((l for l in f if l[0] != "#"), delimiter="\t"):
            if (x["chrom"], int(x["pos"])) in known: continue
            rows = [r for r in rows if not (r["gene"] == x["gene"] and r["change"] == x["cdna"] and "pos" not in r)]
            rows.append(dict(id=x["id"], gene=x["gene"], pheno=x["phenotype"], change=x["cdna"], chrom=x["chrom"], pos=int(x["pos"]),
                             type="sub", ref=x["ref"], alt=x["alt"], kind=x["kind"], note=""))
    with ThreadPoolExecutor(8) as ex:
        bases = list(ex.map(lambda r: gc.seq(r["chrom"], r["pos"], r["pos"]) if "pos" in r else "", rows))
        rows = list(ex.map(genotype, rows, bases))
    json.dump(rows, open(O, "w"), indent=1)
    with open(os.path.join(D, "targets.fa"), "w") as f:       # +-75 bases around each position, to pull out raw reads
        for r in rows:
            if "pos" in r: f.write(f">{r['chrom']}:{r['pos']}\n{gc.seq(r['chrom'], max(1, r['pos'] - 75), r['pos'] + 75)}\n")
    print(len({r["id"] for r in rows}), "published variants,", sum("pos" in r for r in rows), "positions placed on felCat9")
