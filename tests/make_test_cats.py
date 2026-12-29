"""Make a small, entirely made-up cat family to test the tool: two unrelated parents and their two kittens.
Usage: make_test_cats.py gvcf OUT_DIR [felCat9.fa]             gVCFs, settings files and truth.json
       make_test_cats.py reads OUT_DIR felCat9.fa targets.fa   interleaved FASTQs (chrM, panel positions, background)
Without a genome file, reference letters are placeholders (enough for the relatedness steps). No real cat's DNA is used."""
import bisect, gzip, json, mmap, os, random, subprocess, sys
from collections import Counter
from multiprocessing import Pool

CHROMS = "A1 A2 A3 B1 B2 B3 B4 C1 C2 D1 D2 D3 D4 E1 E2 E3 F1 F2 X".split()
LENGTH = dict(zip(CHROMS, (242100913, 171471747, 143202405, 208212889, 155302638, 149751809, 144528695, 222790142, 161193150,
                           117648028, 90186660, 96884206, 96521652, 63494689, 64340295, 44648284, 71664243, 85752456, 130557009)))
CATS = {"TestMum": "F", "TestDad": "M", "TestSister": "F", "TestBrother": "M"}
PAIRS = {"siblings": ("TestSister", "TestBrother", (2, 2)), "parent_child": ("TestMum", "TestBrother", (5, 2)),
         "child_parent_no_ages": ("TestBrother", "TestMum", (None, None)), "unrelated": ("TestMum", "TestDad", (5, None))}   # with their ages
SITES_PER_MB, DEPTH = 500, 30
# Planted variants: gene, chromosome, felCat9 position, plus-strand change (or bases deleted), which parental copies carry it
PLANTED = [("F12", "A1", 175382065, "G", "C", "m1 d1"), ("CMAH", "B2", 4938728, "T", "A", "m1 d1 d2"),
           ("CEP290", "B4", 112522818, "C", "A", "d1 d2"), ("PKLR", "F1", 70310110, "G", "A", "d1 d2"),
           ("PKD1", "E3", 42858112, "C", "A", "d1"), ("HMBS", "D1", 16544592, "del", 3, "m1"),
           ("MLPH", "C1", 219396820, "del", 1, "m1 d2"), ("MTM1", "X", 125938001, "C", "T", "m1")]
REFERENCE_CARRIES = {"CEP290"}      # the reference cat has the disease variant, so here the planted change is the healthy letter

class Genome:
    def __init__(s, path):
        s.path = path
        if path:
            s.f = open(path, "rb"); s.m = mmap.mmap(s.f.fileno(), 0, access=mmap.ACCESS_READ)
            s.i = {f[0]: tuple(map(int, f[1:5])) for f in (l.split("\t") for l in open(path + ".fai"))}
    def get(s, chrom, a, b):          # 1-based, inclusive
        if not s.path: return "A" * (b - a + 1)
        _, off, w, lw = s.i["chr" + chrom]; o = lambda p: off + (p - 1) // w * lw + (p - 1) % w
        return s.m[o(a):o(b) + 1].replace(b"\n", b"").decode().upper()

def gamete(rng, length, rate=1.9e-8):
    """[(start, copy)] - which of the parent's two copies is passed on (domestic cat rates from Li et al. 2016)"""
    k, p, out = rng.getrandbits(1), 0, []
    while p < length:
        out.append((p, k)); p += rng.expovariate(rate); k = 1 - k
    return out
at = lambda g, p: g[bisect.bisect_right(g, (p, 9)) - 1][1]

def inherit(chrom):
    """for every cat, a function position -> its two ancestral copies (None = Y, so no second X)"""
    rng = random.Random("inherit" + chrom); L = LENGTH[chrom]; X = chrom == "X"
    H = {"TestMum": lambda p: ("m1", "m2"), "TestDad": lambda p: ("d1", None if X else "d2")}
    for kid, sex in CATS.items():
        if kid in H: continue
        gm = gamete(rng, L, 0.85e-8 if X else 2.51e-8)
        gd = gamete(rng, L, 1.47e-8)
        H[kid] = lambda p, gm=gm, gd=gd, sex=sex: (f"m{at(gm, p) + 1}", (None if sex == "M" else "d1") if X else f"d{at(gd, p) + 1}")
    return H

def one_chrom(job):
    chrom, folder, fasta = job
    rng = random.Random("sites" + chrom); G, H, L = Genome(fasta), inherit(chrom), LENGTH[chrom]; num = CHROMS.index(chrom) + 1
    ev = {}
    for _ in range(L * SITES_PER_MB // 1_000_000):
        p = rng.randrange(1000, L - 1000); f = rng.uniform(.2, .8); ev[p] = (None, None, {h for h in ("m1", "m2", "d1", "d2") if rng.random() < f})
    for g, c, p, r, a, who in PLANTED:
        if c != chrom: continue
        for q in [q for q in ev if abs(q - p) < 60]: del ev[q]
        ev[p - 1 if r == "del" else p] = (r, a, set(who.split()))
    out = {c: open(f"{folder}/{c}.{num}.part", "w") for c in CATS}; last = dict.fromkeys(CATS, 0)
    def block(c, a, b):
        if a > b: return
        d = DEPTH // 2 if chrom == "X" and CATS[c] == "M" else DEPTH
        out[c].write(f"{num}\t{a}\t.\t{G.get(chrom, a, a)}\t<NON_REF>\t.\t.\tEND={b}\tGT:DP:GQ:MIN_DP:PL\t0/0:{d}:{min(99, 3*d)}:{d}:0,90,1350\n")
    for p in sorted(ev):
        r, a, who = ev[p]; end = p
        if r == "del": ref = G.get(chrom, p, p + a); alt = ref[0]; end = p + a
        else:
            ref = G.get(chrom, p, p)
            if ref == "N": continue
            if r and fasta and ref != r: raise ValueError(f"reference mismatch at {chrom}:{p}")
            alt = a or random.Random(p).choice([b for b in "ACGT" if b != ref])
        for c in CATS:
            haps = [h for h in H[c](p) if h]; n = sum(h in who for h in haps)
            if not n: continue
            d = max(12, min(45, round(rng.gauss(DEPTH, 4)))) if len(haps) == 2 else max(8, min(22, round(rng.gauss(DEPTH / 2, 2))))
            het = n < len(haps); x = max(round(.3 * d), min(round(.7 * d), sum(rng.random() < .5 for _ in range(d)))) if het else d
            block(c, last[c] + 1, p - 1); last[c] = end
            out[c].write(f"{num}\t{p}\t.\t{ref}\t{alt},<NON_REF>\t500\t.\tDP={d}\tGT:AD:DP:GQ:PL\t{'0/1' if het else '1/1'}:{d-x},{x},0:{d}:99:500,0,500,600,600,900\n")
    for c in CATS: block(c, last[c] + 1, L); out[c].close()
    # truth: how many copies each pair shares, sampled every 0.1 Mb
    share = {k: Counter(len({*H[a](p)} & {*H[b](p)} - {None}) for p in range(50_000, L, 100_000)) for k, (a, b, _) in PAIRS.items()}
    copies = {f"{g} {c}:{p}": {k: [sum((h in who.split()) != (g in REFERENCE_CARRIES) for h in H[k](p) if h), len([h for h in H[k](p) if h])] for k in CATS}
              for g, c, p, _, _, who in PLANTED if c == chrom}
    return chrom, share, copies

def gvcf(folder, fasta):
    os.makedirs(folder, exist_ok=True)
    with Pool() as P: res = P.map(one_chrom, [(c, folder, fasta) for c in CHROMS], chunksize=1)
    ps = []
    for c in CATS:
        path = f"{folder}/{c}.gvcf.gz"
        with open(path, "wb") as o:
            z = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=o)
            z.stdin.write(("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={i},length={LENGTH[n]}>\n" for i, n in enumerate(CHROMS, 1)) +
                           f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{c}\n").encode())
            for i in range(1, 20):
                part = f"{folder}/{c}.{i}.part"; z.stdin.write(open(part, "rb").read()); os.remove(part)
            z.stdin.close()
            if z.wait(): sys.exit("bgzip failed")
        ps.append(subprocess.Popen(["tabix", "-f", "-p", "vcf", path]))
    if any(p.wait() for p in ps): sys.exit("tabix failed")
    truth = dict(sharing={}, x_match={}, planted={k: v for _, _, cp in res for k, v in cp.items()})
    for k, (a, b, ages) in PAIRS.items():
        t = sum((s[k] for c, s, _ in res if c != "X"), Counter()); x = next(s[k] for c, s, _ in res if c == "X")
        truth["sharing"][k] = [t[i] / sum(t.values()) for i in (0, 1, 2)]; truth["x_match"][k] = 1 - x[0] / sum(x.values())
        json.dump(dict(cats=[dict(name=c, sex=CATS[c], **({} if age is None else {"age_years": age}), gvcf=f"{folder}/{c}.gvcf.gz", fastq=f"{folder}/{c}.fastq.gz") for c, age in zip((a, b), ages)]), open(f"{folder}/{k}.json", "w"), indent=1)
    json.dump(truth, open(f"{folder}/truth.json", "w"), indent=1)

def reads(job):
    cat, folder, fasta, targets = job; G = Genome(fasta); rng = random.Random("reads" + cat); n = 0
    comp = str.maketrans("ACGTN", "TGCAN"); path = f"{folder}/{cat}.fastq.gz"
    with gzip.open(path, "wt", compresslevel=1) as o:
        def pair(seq):                    # seq = one DNA fragment
            nonlocal n; n += 1
            if rng.random() < .5: seq = seq.translate(comp)[::-1]
            for k, s in ((1, seq[:150]), (2, seq[-150:].translate(comp)[::-1])):
                s = "".join(rng.choice("ACGT") if rng.random() < .002 else b for b in s)
                o.write(f"@made_up_{cat}_{n} {k}:N:0\n{s}\n+\n{'I' * len(s)}\n")
        size = lambda: max(300, min(520, round(rng.gauss(400, 40))))
        mt = mito(G, "d" if cat == "TestDad" else "m"); L = len(mt)
        for _ in range(60 * L // 300): p, z = rng.randrange(L), size(); pair((mt + mt[:600])[p:p + z])
        for l in open(targets):
            if l[0] != ">": continue
            chrom, p = l[1:].split(":"); p = int(p); haps = [h for h in inherit(chrom)[cat](p) if h]
            for h in haps:
                a, b = p - 600, p + 600; s = G.get(chrom, a, b)
                for g, c, q, r, alt, who in PLANTED:       # rightmost first is not needed: planted variants are far apart
                    if c == chrom and a + 50 < q < b - 50 and h in who.split():
                        s = s[:q - a] + ("" if r == "del" else alt) + s[q - a + (alt if r == "del" else 1):]
                for _ in range(len(s) * DEPTH // 2 // 300): z = size(); x = rng.randrange(len(s) - z); pair(s[x:x + z])
        for _ in range(20000):                              # background that should be ignored
            c = rng.choice(CHROMS); z = size(); p = rng.randrange(1, LENGTH[c] - 600); s = G.get(c, p, p + z)
            if "N" not in s: pair(s)
    return cat

def mito(G, who):
    s = list(G.get("M", 1, G.i["chrM"][0])); rng = random.Random("mito" + who)
    for p in rng.sample(range(200, len(s) - 200), 40): s[p] = {"A": "G", "G": "A", "C": "T", "T": "C"}.get(s[p], "A")
    return "".join(s)

if __name__ == "__main__":
    mode, folder = sys.argv[1], os.path.abspath(sys.argv[2])
    if mode == "gvcf": gvcf(folder, sys.argv[3] if len(sys.argv) > 3 else None)
    else:
        with Pool(4) as P: P.map(reads, [(c, folder, *sys.argv[3:5]) for c in CATS])
        t = json.load(open(folder + "/truth.json")); G = Genome(sys.argv[3]); a, b = mito(G, "m"), mito(G, "d")
        t["mito_differences"] = sum(x != y for x, y in zip(a, b)); json.dump(t, open(folder + "/truth.json", "w"), indent=1)
