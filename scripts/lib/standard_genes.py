"""Effects of one cat's differences on every protein-coding gene in the standard genome (longest coding version of each gene).
Usage: standard_genes.py CAT_DIR genomic.fa genomic.gtf.gz   (reads differences.tsv, writes protein_effects.tsv)"""
import bisect,gzip,re,subprocess,sys
from collections import defaultdict,Counter
B="TCAG"; AA="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE={a+b+c:AA[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
rc=lambda s:s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
def load(R,CH):
    tx={}; bad=set(); prod={}
    for l in gzip.open(R,"rt"):
        if l[0]=="#": continue
        f=l.rstrip("\n").split("\t")
        if f[0] not in CH or f[2] not in("CDS","stop_codon"): continue
        g=re.search(r'gene "([^"]+)"',f[8]) or re.search(r'gene_id "([^"]+)"',f[8]); t=re.search(r'transcript_id "([^"]*)"',f[8]).group(1); g=g.group(1)
        x=tx.setdefault((f[0],g,t),{"c":[], "s":f[6]}); x["c"].append((int(f[3]),int(f[4])))
        p=re.search(r'product "([^"]+)"',f[8])
        if p: prod.setdefault(g,p.group(1))
        if 'exception "' in f[8] or "low quality" in f[8].lower(): bad.add(g)
    genes=defaultdict(list)
    for (c,g,t),x in tx.items():
        m=[]
        for a,b in sorted(x["c"]):
            if m and a<=m[-1][1]+1:m[-1][1]=max(m[-1][1],b)
            else:m.append([a,b])
        genes[c,g].append(dict(t=t,s=x["s"],c=m,n=sum(b-a+1 for a,b in m)))
    for v in genes.values(): v.sort(key=lambda x:-x["n"])
    return genes,bad,prod
class T:
    def __init__(s,x,dna):
        s.x=x; s.dna=dna; s.pos=[p for a,b in x["c"] for p in range(a,b+1)]
        if x["s"]=="-": s.pos.reverse()
        s.idx={p:i for i,p in enumerate(s.pos)}; s.neg=x["s"]=="-"
        s.cds="".join(s.b(p) for p in s.pos); s.aa="".join(CODE.get(s.cds[i:i+3],"X") for i in range(0,len(s.cds)-2,3))
        s.ok=s.aa[:1]=="M" and s.aa.find("*")==len(s.aa)-1 and len(s.cds)%3==0
    def b(s,p): c=s.dna[p-1]; return rc(c) if s.neg else c
    def eff(s,pos,ref,alt):
        while len(ref)>1 and len(alt)>1 and ref[-1]==alt[-1]: ref,alt=ref[:-1],alt[:-1]
        while len(ref)>1 and len(alt)>1 and ref[0]==alt[0]: ref,alt,pos=ref[1:],alt[1:],pos+1
        c=s.x["c"]
        if len(ref)==len(alt)==1:
            if pos in s.idx:
                i=s.idx[pos];k=i//3;q=list(s.cds[3*k:3*k+3])
                if len(q)<3:return None
                q[i%3]=rc(alt) if s.neg else alt; a,b=s.aa[k],CODE.get("".join(q),"X")
                if a==b:return ("synonymous",f"p.{a}{k+1}=")
                return ("stop_gained" if b=="*" else "stop_lost" if a=="*" else "start_lost" if k==0 else "missense",f"c.{i+1} p.{a}{k+1}{b}")
            for n,(a,b) in enumerate(c):
                if (n and pos in(a-2,a-1)) or (n<len(c)-1 and pos in(b+1,b+2)): return ("splice",f"at {pos}")
            return None
        if len(alt)>len(ref): sp=[pos] if pos in s.idx and pos+1 in s.idx else []
        else: sp=[p for p in range(pos+1,pos+len(ref)) if p in s.idx]
        if sp:
            d=len(alt)-len(ref);i=min(s.idx[p] for p in sp);k=min(i//3,len(s.aa)-1)
            if len(alt)<len(ref) and len(sp)<len(ref)-1: return ("splice",f"deletion across exon edge {pos}")
            return ("inframe_indel" if d%3==0 else "frameshift",f"c.{i+1} near p.{s.aa[k]}{k+1} ({d:+d})")
        if len(ref)>len(alt):
            for n,(a,b) in enumerate(c):
                for z in ([a-2,a-1] if n else [])+([b+1,b+2] if n<len(c)-1 else []):
                    if pos<z<pos+len(ref):return ("splice",f"indel at {pos}")
        return None
HEART="MYBPC3 MYH7 TNNT2 TNNI3 TPM1 ACTC1 MYL2 MYL3 TNNC1 ALMS1 LMNA DSP PKP2 DSG2 DSC2 JUP TTN FLNC PLN CSRP3 TTR GLA LAMP2 PRKAG2 GAA JPH2 ACTN2 DES BAG3 RBM20 ALPK3 NEXN VCL KCNQ1 KCNH2 SCN5A RYR2".split()
CLOT="F2 F5 F7 F8 F9 F10 F11 F12 F13A1 F13B FGA FGB FGG SERPINC1 PROC PROS1 PROCR THBD SERPIND1 SERPINF2 PLG PLAT SERPINE1 VWF ADAMTS13 TFPI KLKB1 KNG1 MTHFR CBS GP1BA ITGA2B ITGB3 JAK2 CALR MPL PIGA CPB2 HRG P2RY1 P2RY12".split()
BREAK={"stop_gained","frameshift","splice","start_lost","stop_lost"}
def strict(E):
    """Leave out the least reliable predictions: other versions of the gene unaffected, irregular or low-quality gene models,
    the last 5% of the protein, and genes with several breaks (usually a gene-model error, or changes that cancel out)."""
    n=Counter(e["gene"] for e in E if e["type"] in BREAK); out=[]
    for e in E:
        m=re.search(r"p\.\D(\d+)",e["change"]); where=int(m.group(1))/e["aa"] if m else .5
        if e["type"] in("stop_gained","frameshift","splice") and e["hit"]==e["of"] and e["ok"] and where<.95 and n[e["gene"]]==1: out.append(e)
    return out
def main(D,FA,GTF):
    CH=[l.split("\t")[0] for l in open(FA+".fai") if l.startswith("NC_0583")]
    genes,bad,prod=load(GTF,CH); var=defaultdict(list); E=[]
    for l in open(D+"/differences.tsv"):
        c,p,r,a,gt,dp,ad,q=l.rstrip("\n").split("\t"); var[c].append((int(p),r,a.split(","),gt,int(dp),ad))
    for c in CH:
        s=subprocess.run(["samtools","faidx",FA,c],capture_output=True,text=True,check=True).stdout
        dna=s.split("\n",1)[1].replace("\n","").upper(); v=sorted(var[c],key=lambda x:x[0]); ps=[x[0] for x in v]
        for (cc,g),ts in genes.items():
            if cc!=c: continue
            hits={}
            for a,b in ts[0]["c"]:
                for h in v[bisect.bisect_left(ps,a-60):bisect.bisect_right(ps,b+3)]: hits[h[0],h[1],tuple(h[2])]=h
            if not hits: continue
            t0=T(ts[0],dna); other=None
            for p,r,als,gt,dp,ad in sorted(hits.values(),key=lambda x:x[0]):
                for i,al in enumerate(als,1):
                    k=gt.split("/").count(str(i)); e=k and t0.eff(p,r,al)
                    if not e: continue
                    hit=of=1
                    if e[0] in BREAK:
                        if other is None: other=[T(x,dna) for x in ts[1:]]
                        hit=1+sum((o.eff(p,r,al) or("",))[0] in BREAK for o in other); of=len(ts)
                    E.append(dict(chrom=c,pos=p,ref=r,alt=al,copies=k,depth=dp,reads=ad,gene=g,type=e[0],change=e[1],aa=len(t0.aa),hit=hit,of=of,ok=t0.ok and g not in bad,product=prod.get(g,"")))
    with open(D+"/protein_effects.tsv","w") as o:
        o.write("chrom\tpos\tref\talt\tcopies\tdepth\treads\tgene\ttype\tchange\tprotein_length\tversions_hit\tversions\tgene_model_ok\tproduct\n")
        for e in E: o.write("\t".join(map(str,e.values()))+"\n")
    S=strict(E); n=Counter((e["type"],e["copies"]) for e in E); show=lambda e:f"  {e['gene']} {e['type'].replace('_',' ')} {e['change']}: {e['copies']} cop{'y' if e['copies']==1 else 'ies'} (reads {e['reads']}) {e['product'][:60]}"
    print("\nCHANGES PREDICTED TO BREAK GENES")
    print("Computer predictions, not diagnoses. Every cat has many, and many are harmless or errors in the reference or gene list.")
    print(f"  {len({g for _,g in genes})} genes checked; {n['missense',1]+n['missense',2]} single amino acid changes")
    print(f"  {len(S)} predicted breaks after removing the least reliable; two copies of {sum(e['copies']==2 for e in S)}")
    print("  Full list: protein_effects.tsv")
    for t,G in(("HEART",HEART),("CLOTTING",CLOT)):
        x=[e for e in E if e["gene"] in G and e["type"] not in("synonymous","missense")]; m=[e for e in E if e["gene"] in G and e["type"]=="missense"]
        print(f"\n{t} GENES: {sum((c,g) in genes for c in CH for g in G)} of {len(G)} found in the gene list")
        for e in x+m: print(show(e))
        if not x+m: print("  no protein changes found")
    x=[e for e in S if not e["gene"].startswith("LOC") and e["copies"]==2]; print("\nTWO-COPY PREDICTED BREAKS IN NAMED GENES"); print("\n".join(map(show,x)) or "  none")
if __name__=="__main__": main(*sys.argv[1:])
