"""Look up specific published feline variants in both cats (run after gene_check.py).
Usage: python3 known_variants.py
"""
import gene_check as gc
MYH7 = "LOC101096736"          # felCat9 annotation's name for MYH7
gc.GENES += [MYH7, "P2RY1", "P2RY12"]
tx = gc.transcripts(); G = {g: gc.Gene(g, tx[g]) for g in ("MYBPC3", MYH7, "ALMS1", "F12", "TNNT2", "PROC", "F5", "P2RY1", "P2RY12")}

def show(label, chrom, p, w=0):
    print(f"\n{label}: chr{chrom}:{p}")
    for cat in gc.CATS:
        for r in gc.records(cat, chrom, p-w, p+w):
            print(f"   {cat:5} {r['pos']}-{r['end']} {r['ref'][:15]}>{','.join(r['alts'])[:30]} GT={'/'.join(r['gt'])} depth={r['dp']} GQ={r['gq']} AD={r['ad']}")

def cds(g, c, name):
    o = G[g]; p = o.pos[c-1]; k = (c-1)//3
    show(f"{name} [reference base {o.cds[c-1]}, codon {k+1} = {o.aa[k]}]", o.t["chrom"], p)

if __name__ == "__main__":
    cds("MYBPC3", 91, "MYBPC3 A31P c.91G>C"); cds("MYBPC3", 220, "MYBPC3 A74T c.220G>A")
    # felCat9 numbering differs slightly from the paper's, so check both candidate CGG (Arg) codons
    cds("MYBPC3", 2446, "MYBPC3 R818W/R820W candidate codon 816 (...FRWMRLN)"); cds("MYBPC3", 2455, "MYBPC3 R818W/R820W candidate codon 819")
    cds(MYH7, 5647, "MYH7 E1883K c.5647G>A")
    show("ALMS1 G/C variant (Akiyama 2023 position)", "A3", 92439157)
    t = G["TNNT2"]; p = t.pos[94]; show("TNNT2 c.95-108G>A", t.t["chrom"], p+108 if t.t["strand"] == "-" else p-108)
    print("   c.94/c.95 adjacent positions (must be an exon boundary):", t.pos[93], t.pos[94])
    cds("F12", 1321, "F12 c.1321delC"); p = G["F12"].pos[1320]; show("F12 around c.1321", "A1", p, 6)
    cds("F12", 1549, "F12 Q517* c.1549C>T"); cds("F12", 1631, "F12 G544A c.1631G>C")
    cds("P2RY1", 707, "P2RY1 A236G c.707C>G (weaker clopidogrel response)")
    cds("PROC", 175, "PROC c.175 (exon present in only 2 of 4 predicted transcripts)")
    print("\nprotein starts:", {g: G[g].aa[:75] for g in ("PROC", "F12")})
    o = G["F5"]; print("F5 'RGIQ' (Leiden-like) site:", [(m, o.aa[m-6:m+8]) for m in range(len(o.aa)) if o.aa[m:m+4] == "RGIQ"])
    for m in range(len(o.aa)):
        if o.aa[m:m+4] == "RGIQ":
            for i in range(3): cds("F5", 3*m+1+i, "F5 Leiden-equivalent codon")
    # MYH7 is not listed by gene_check because of its annotation name
    for g in (MYH7,):
        _, o, f, cov = gc.analyse((g, tx[g])); print("\nMYH7 coverage", cov); [print("  ", *k, dict(v)) for k, v in f.items()]
