"""Look for protein-changing variants in heart and clotting genes in both cats.

Usage: python3 gene_check.py   (needs the genome and annotation that 2_health.sh downloads)
Reports, per gene, coding coverage and every protein-altering or splice variant,
using the transcript with the longest coding sequence. Not a clinical test.
"""
import gzip, os, re, subprocess
import config
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
GTF, FASTA = os.path.join(config.REF, "felCat9.ncbiRefSeq.gtf.gz"), os.path.join(config.REF, "felCat9.fa")
CATS = config.GVCF
HEART = """MYBPC3 MYH7 LOC101096736 TNNT2 TNNI3 TPM1 ACTC1 MYL2 MYL3 TNNC1 ALMS1 LMNA DSP PKP2 DSG2 DSC2 JUP TTN FLNC PLN CSRP3
TTR GLA LAMP2 PRKAG2 GAA JPH2 ACTN2 DES BAG3 RBM20 ALPK3 NEXN VCL KCNQ1 KCNH2 SCN5A RYR2""".split()
# felCat9 NCBI annotation names MYH7 as LOC101096736
GENE_LABELS = {"LOC101096736": "MYH7 (LOC101096736)"}
CLOT = """F2 F5 F7 F8 F9 F10 F11 F12 F13A1 F13B FGA FGB FGG SERPINC1 PROC PROS1 PROCR THBD SERPIND1 SERPINF2 PLG PLAT
SERPINE1 VWF ADAMTS13 TFPI KLKB1 KNG1 MTHFR CBS GP1BA ITGA2B ITGB3 JAK2 CALR MPL PIGA CPB2 HRG""".split()
GENES = HEART + CLOT
CH = {n: str(i) for i, n in enumerate(config.CHROMS, 1)}
B = "TCAG"
CODE = {a+b+c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16*i+4*j+k]
        for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def _int(x):
    return int(x) if x and x != "." else 0

def transcripts():
    tx = defaultdict(lambda: {"cds": []})
    for l in gzip.open(GTF, "rt"):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("CDS", "stop_codon"): continue
        gm = re.search(r'gene_name "([^"]+)"', f[8])
        tm = re.search(r'transcript_id "([^"]+)"', f[8])
        if not gm or not tm: continue
        g = gm.group(1)
        if g not in GENES or f[0][3:] not in CH: continue
        t = tx[g, tm.group(1)]
        t.update(chrom=f[0][3:], strand=f[6]); t["cds"].append((int(f[3]), int(f[4])))
    best = {}
    for (g, n), t in tx.items():
        m = []
        for s, e in sorted(t["cds"]):
            if m and s <= m[-1][1] + 1: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        t.update(cds=m, name=n, len=sum(e-s+1 for s, e in m))
        if g not in best or t["len"] > best[g]["len"]: best[g] = t
    return best

def seq(chrom, s, e):
    o = subprocess.run(["samtools", "faidx", FASTA, f"chr{chrom}:{s}-{e}"], capture_output=True, text=True, check=True).stdout
    d = "".join(o.split("\n")[1:]).upper()
    assert len(d) == e - s + 1
    return d

def records(cat, chrom, s, e):
    o = subprocess.run(["tabix", CATS[cat], f"{CH[chrom]}:{s}-{e}"], capture_output=True, text=True, check=True).stdout
    for l in o.splitlines():
        f = l.split("\t"); v = dict(zip(f[8].split(":"), f[9].split(":")))
        end = re.search(r"(?:^|;)END=(\d+)", f[7])
        yield dict(pos=int(f[1]), end=int(end.group(1)) if end else int(f[1])+len(f[3])-1, ref=f[3], alts=f[4].split(","),
                   gt=re.split(r"[/|]", v["GT"]), gq=_int(v.get("GQ")), dp=_int(v.get("DP")), ad=v.get("AD", ""))

class Gene:
    def __init__(s, g, t):
        s.g, s.t = g, t; s.lo, s.hi = t["cds"][0][0]-10, t["cds"][-1][1]+10
        s.dna = seq(t["chrom"], s.lo, s.hi)
        s.pos = [p for a, b in t["cds"] for p in range(a, b+1)]
        if t["strand"] == "-": s.pos.reverse()
        s.idx = {p: i for i, p in enumerate(s.pos)}
        s.cds = "".join(s.base(p) for p in s.pos)
        s.aa = "".join(CODE.get(s.cds[i:i+3], "X") for i in range(0, len(s.cds)-2, 3))
    def base(s, p):
        b = s.dna[p-s.lo]; return b if s.t["strand"] == "+" else rc(b)
    def effect(s, pos, ref, alt):
        while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]: ref, alt = ref[:-1], alt[:-1]
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]: ref, alt, pos = ref[1:], alt[1:], pos+1
        if len(ref) == len(alt) == 1:
            if pos in s.idx:
                i = s.idx[pos]; k = i//3; c = list(s.cds[3*k:3*k+3])
                if len(c) < 3: return None
                c[i % 3] = alt if s.t["strand"] == "+" else rc(alt)
                a, b = s.aa[k], CODE.get("".join(c), "X")
                if a == b: return None
                kind = "STOP_GAINED" if b == "*" else "STOP_LOST" if a == "*" else "START_LOST" if k == 0 else "missense"
                return f"{kind} c.{i+1} p.{a}{k+1}{b}"
        elif len(ref) == len(alt):
            hit = [p for p in range(pos, pos+len(ref)) if p in s.idx]
            if hit:
                i = min(s.idx[p] for p in hit); j = max(s.idx[p] for p in hit)
                k0, k1 = i//3, min(j//3, len(s.aa)-1); mut = list(s.cds)
                for off, base in enumerate(alt):
                    p = pos + off
                    if p in s.idx: mut[s.idx[p]] = base if s.t["strand"] == "+" else rc(base)
                a = s.aa[k0:k1+1]
                b = "".join(CODE.get("".join(mut[3*k:3*k+3]), "X") for k in range(k0, k1+1))
                if a == b: return None
                kind = "STOP_GAINED" if "*" in b and "*" not in a else "STOP_LOST" if "*" in a and "*" not in b else "START_LOST" if k0 == 0 else "mnv"
                return f"{kind} c.{i+1}_{j+1} p.{a}{k0+1}{b}"
        else:
            span = [p for p in range(pos+1, pos+max(len(ref), 2)) if p in s.idx]
            if len(alt) > len(ref): span = [p for p in (pos, pos+1) if p in s.idx] if (pos in s.idx and pos+1 in s.idx) else []
            if span:
                d = len(alt)-len(ref); i = min(s.idx[p] for p in span)
                return f"{'inframe_indel' if d % 3 == 0 else 'FRAMESHIFT'} c.{i+1} near p.{s.aa[min(i//3, len(s.aa)-1)]}{i//3+1} ({d:+d} bp)"
        is_ins = len(alt) > len(ref) and len(ref) == 1
        for n, (a, b) in enumerate(s.t["cds"]):
            if is_ins and ((n and pos == a - 1) or (n < len(s.t["cds"]) - 1 and pos == b)):
                return f"SPLICE_SITE insertion after {pos}"
            for x in ([a-2, a-1] if n else []) + ([b+1, b+2] if n < len(s.t["cds"])-1 else []):
                if any(q == x for q in range(pos + (len(ref) > 1), pos+len(ref))): return f"SPLICE_SITE at {x}"

def analyse(item):
    g, t = item; G = Gene(g, t); found, cov = defaultdict(dict), {}
    for cat in CATS:
        ok = set()
        for a, b in t["cds"]:
            for r in records(cat, t["chrom"], a-3, b+3):
                if r["gq"] >= 20: ok.update(p for p in range(max(r["pos"], a), min(r["end"], b)+1))
                if r["alts"][0] == "<NON_REF>": continue
                for n in {x for x in r["gt"] if x not in "0."}:
                    alt = r["alts"][int(n)-1]
                    if alt == "<NON_REF>": continue
                    e = G.effect(r["pos"], r["ref"], alt)
                    if e: found[r["pos"], r["ref"], alt, e][cat] = (r["gt"].count(n), r["gq"], r["ad"])
        cov[cat] = len(ok)/len(G.pos)
    return g, G, found, cov

if __name__ == "__main__":
    tx = transcripts()
    missing = [g for g in GENES if g not in tx and not (g == "MYH7" and "LOC101096736" in tx)]
    print("genes not annotated:", missing)
    with ThreadPoolExecutor(6) as ex: res = list(ex.map(analyse, sorted(tx.items(), key=lambda x: GENES.index(x[0]))))
    for g, G, found, cov in res:
        label = GENE_LABELS.get(g, g)
        flag = "" if G.aa[0] == "M" and G.aa.find("*") in (-1, len(G.aa)-1) else " [reference protein irregular]"
        print(f"\n{label} ({'heart' if g in HEART else 'clotting'}) {G.t['name']} chr{G.t['chrom']} {len(G.aa)} codons; coding covered {' '.join(f'{c} {v:.1%}' for c, v in cov.items())}{flag}")
        for (p, r, a, e), c in sorted(found.items()):
            print(f"   {p} {r[:12]}>{a[:12]} {e} | " + " ; ".join(f"{k} copies={c[k][0]} GQ={c[k][1]} AD={c[k][2]}" if k in c else f"{k} -" for k in CATS))
