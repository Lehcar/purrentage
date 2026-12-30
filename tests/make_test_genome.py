"""Make a tiny, entirely made-up "standard genome" and raw reads for two cats with known answers, to test align_reads.sh and step 6.
Usage: make_test_genome.py OUT_DIR"""
import gzip, json, os, random, sys
from multiprocessing import Pool
D = os.path.abspath(sys.argv[1]); R = D + "/reference"; COMP = str.maketrans("ACGT", "TGCA"); DEPTH = 30
LEN = {"NC_058368.1": 4_000_000, "NC_058369.1": 4_000_000, "NC_058386.1": 1_000_000}      # stand-ins for A1, A2 and X
GENE = dict(chrom="NC_058369.1", start=500_001, codons=300)                               # one made-up gene, called MYBPC3 so it is reported
# cat -> chromosome -> the two copies. "ref" is the reference cat's own copy, so TestChild looks like a kitten of the reference cat on A1.
CATS = {"TestChild": ("F", {"NC_058368.1": ("ref", "a"), "NC_058369.1": ("b", "c"), "NC_058386.1": ("d", "e")}),
        "TestInbred": ("M", {"NC_058368.1": ("f", "g"), "NC_058369.1": ("h", "h"), "NC_058386.1": ("i",)})}
STOP = GENE["start"] + 3 * 100; VARIANT = ("NC_058368.1", 2_500_000)                       # a stop in the gene, and one "published" variant
CARRY = {"stop": {"b", "h"}, "variant": {"a"}}

def genome():
    rng = random.Random("genome"); G = {c: rng.choices("ACGT", k=n) for c, n in LEN.items()}
    s = GENE["start"] - 1; codon = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    seq = "ATG" + "".join(rng.choice(codon) for _ in range(GENE["codons"] - 2)) + "TAA"; seq = seq[:300] + "CAG" + seq[303:]      # CAG -> TAG makes the stop
    G[GENE["chrom"]][s:s + len(seq)] = seq; G[VARIANT[0]][VARIANT[1] - 1] = "G"; return G
def copy(G, c, name):
    s = G[c][:]
    if name == "ref": return "".join(s)
    rng = random.Random(name); exon = range(GENE["start"] - 100, GENE["start"] + 3 * GENE["codons"] + 100) if c == GENE["chrom"] else ()
    for p in rng.sample(range(500, len(s) - 500), len(s) // 600):
        if p not in exon and (c, p + 1) != VARIANT: s[p] = rng.choice([b for b in "ACGT" if b != s[p]])
    # common variants: at these spots the reference cat has the rare version and every other copy differs, as in real cats
    rng = random.Random("common" + c)
    for p in rng.sample(range(500, len(s) - 500), len(s) // 1200):
        if p not in exon and (c, p + 1) != VARIANT: s[p] = rng.choice([b for b in "ACGT" if b != G[c][p]])
    if c == GENE["chrom"] and name in CARRY["stop"]: s[STOP - 1] = "T"
    if c == VARIANT[0] and name in CARRY["variant"]: s[VARIANT[1] - 1] = "A"
    return "".join(s)
def reads(cat):
    G = genome(); rng = random.Random("reads" + cat); sex, chroms = CATS[cat]; H = [copy(G, c, n) for c, names in chroms.items() for n in names]; n = 0
    with gzip.open(f"{D}/{cat}.fastq.gz", "wt", compresslevel=1) as o:
        for h in rng.sample([i for i, s in enumerate(H) for _ in range(len(s) * DEPTH // 2 // 300)], sum(len(s) * DEPTH // 2 // 300 for s in H)):
            z = rng.randrange(320, 480); p = rng.randrange(len(H[h]) - z); f = H[h][p:p + z]; n += 1
            if rng.random() < .5: f = f.translate(COMP)[::-1]
            for k, s in ((1, f[:150]), (2, f[-150:].translate(COMP)[::-1])):
                if rng.random() < .3: e = rng.randrange(150); s = s[:e] + rng.choice("ACGT") + s[e + 1:]
                o.write(f"@made_up_{cat}_{n} {k}:N:0\n{s}\n+\n{'I' * 150}\n")

if __name__ == "__main__":
    os.makedirs(R + "/fca126"); os.makedirs(R + "/panel"); G = genome()
    with open(R + "/fca126/genomic.fa", "w") as o:
        for c, s in G.items(): s = "".join(s); o.write(f">{c}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    a, b = GENE["start"], GENE["start"] + 3 * GENE["codons"] - 1; tag = 'gene_id "MYBPC3"; transcript_id "TEST_1"; gene "MYBPC3"; product "made-up protein";'
    with gzip.open(R + "/fca126/genomic.gtf.gz", "wt") as o: o.write(f"{GENE['chrom']}\ttest\tCDS\t{a}\t{b - 3}\t.\t+\t0\t{tag}\n{GENE['chrom']}\ttest\tstop_codon\t{b - 2}\t{b}\t.\t+\t0\t{tag}\n")
    json.dump([dict(id="1", gene="MADEUP", pheno="Made-up condition", asm="F.catus_Fca126_mat1.0", g=f"{VARIANT[0]}:g.{VARIANT[1]}G>A", c="c.1G>A", parts=[["sub", str(VARIANT[1]), "G", "A"]])], open(R + "/panel/variants.json", "w"))
    json.dump(dict(cats=[dict(name=c, sex=s, gvcf=f"{D}/{c}.gvcf.gz", fastq=f"{D}/{c}.fastq.gz") for c, (s, _) in CATS.items()]), open(D + "/cats.json", "w"))
    with Pool(2) as P: P.map(reads, CATS)
