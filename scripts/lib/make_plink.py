"""Write PLINK bed/bim/fam (autosomes) from extract_snps output, with the same site filters as relatedness.py.
Usage: make_plink.py DIR OUTPREFIX (run relatedness.py first).  Allele letters are placeholders (G = variant, A = reference)."""
import sys
import config
from multiprocessing import Pool
D,O=sys.argv[1:3]; n1,n2=config.NAMES; m1,m2=map(float,open(f"{D}/medians.txt").read().split())
C=(3,2,0)   # copies of variant (A1) 0,1,2 -> PLINK bits 11,10,00
def ok(g,r,a):
    t=r+a
    if not t: return False
    f=a/t; return (f<=.05,.25<=f<=.75,f>=.95)[g]
def chrom(c):
    bed=bytearray(); bim=[]
    for l in open(f"{D}/{c}.tsv"):
        _,p,a,b,qa,qb,da,db,ra,aa,rb,ab=map(int,l.split("\t"))
        if qa<40 or qb<40 or not(.5*m1<=da<=1.6*m1 and .5*m2<=db<=1.6*m2) or not ok(a,ra,aa) or not ok(b,rb,ab): continue
        bed.append(C[a]|C[b]<<2); bim.append(f"{c}\t{c}:{p}\t{1.9*p/1e6:.6f}\t{p}\tG\tA\n")   # ~1.9 cM/Mb (Li et al. 2016)
    return bytes(bed),"".join(bim)
if __name__=="__main__":
    with Pool() as P, open(O+".bed","wb") as B, open(O+".bim","w") as M:
        B.write(b"\x6c\x1b\x01")
        for b,m in P.imap(chrom,range(1,19)): B.write(b); M.write(m)
    open(O+".fam","w").write("".join(f"{n} {n} 0 0 {2 if config.SEX[n]=='F' else 1} -9\n" for n in (n1,n2)))
