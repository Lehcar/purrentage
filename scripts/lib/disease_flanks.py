"""Step 1 of disease panel: fetch +-150 bp around each OMIA variant from the public Fca126 genome (UCSC).
Usage: disease_flanks.py omia_variants.tsv OUT_DIR   -> variants.json, flanks.fa   (no cat data is sent)"""
import json,os,re,sys,time,urllib.request
from concurrent.futures import ThreadPoolExecutor
T,O=sys.argv[1:3]; F=150
R=[l.rstrip("\n").split("\t") for l in open(T)]; i=next(k for k,r in enumerate(R) if r[0]=="OMIA Variant ID")
CHR=dict(zip("A1 A2 A3 B1 B2 B3 B4 C1 C2 D1 D2 D3 D4 E1 E2 E3 F1 F2 X".split(),range(58368,58387)))
V=[]
for r in R[i+1:]:
    if len(r)<16: continue
    g=r[13].replace(" ",""); v=dict(id=r[0],pheno=r[4],gene=r[5],vtype=r[7],avcg=r[10],asm=r[11],chrom=r[12],g=g,c=r[14],p=r[15],breeds=r[3],year=r[18] if len(r)>18 else "")
    v["parts"]=[]
    m=re.search(r"g[.:]g?\.?(\[?.*)$",g) or re.match(r"NC_\d+\.\d+:(.*)$",g); body=(m.group(1) if m else "").strip("[].")
    for x in body.split(";"):
        for pat,k in((r"^(\d+)([ACGT])>([ACGT])$","sub"),(r"^(\d+)(?:_(\d+))?del$","del"),(r"^(\d+)(?:_(\d+))?dup[ACGT]*$","dup"),(r"^(\d+)_(\d+)ins([ACGT]+)$","ins"),(r"^(\d+)(?:_(\d+))?deinsTG$","di"),(r"^(\d+)(?:_(\d+))?delins([ACGT]+)$","di"),(r"^(\d+)_(\d+)inv$","inv"),(r"^(\d+)$","pos"),(r"^(\d+)=$","pos")):
            q=re.match(pat,x)
            if q: v["parts"].append([k]+list(q.groups())); break
    V.append(v)
def fetch(a):
    chrom,s,e,new=a; gen="GCF_018350175.1" if new else "felCat9"; c=f"NC_0{CHR[chrom]}.1" if new else "chr"+chrom
    for t in range(4):
        try: return json.load(urllib.request.urlopen(f"https://api.genome.ucsc.edu/getData/sequence?genome={gen};chrom={c};start={s};end={e}",timeout=40))["dna"].upper()
        except Exception as x: err=x; time.sleep(1+t)
    return f"ERR {err}"
J=[]
for v in V:
    for n,p in enumerate(v["parts"]):
        s=int(p[1]); e=int(p[2]) if p[0]!="sub" and len(p)>2 and p[2] and p[2].isdigit() else s
        if e-s<=60 and v["chrom"] in CHR: J.append((v,n,s,e))
with ThreadPoolExecutor(8) as ex: S=list(ex.map(lambda j:fetch((j[0]["chrom"],j[2]-1-F,j[3]+F,"Fca126" in j[0]["asm"])),J))
ok = 0
with open(O+"/flanks.fa.part","w") as o:
    for (v,n,s,e),q in zip(J,S):
        if q.startswith("ERR"): print(v["id"],q); continue
        v.setdefault("ref",{})[n]=q[F:len(q)-F]; o.write(f">{v['id']}_{n}\n{q}\n"); ok += 1
if not ok:
    os.remove(O+"/flanks.fa.part")
    sys.exit("Could not download flanking sequences from UCSC; check network connection and retry.")
os.replace(O+"/flanks.fa.part", O+"/flanks.fa")
if ok < len(J):
    print(f"WARNING: {len(J)-ok} of {len(J)} variants could not be downloaded and will be listed as not tested. To try again, delete {O} and rerun.", file=sys.stderr)
with open(O+"/variants.json.part","w") as o: json.dump(V,o)
os.replace(O+"/variants.json.part", O+"/variants.json")
print(len(V),"variants;",len(J),"small enough to test;",ok,"fetched; without coordinates or too large:",[(v["id"],v["gene"],v["pheno"][:30]) for v in V if not v.get("ref")])
bad=[(v["id"],v["gene"],v["parts"][0],v["ref"].get(0)) for v in V if v.get("ref") and v["parts"][0][0]=="sub" and v["ref"].get(0)!=v["parts"][0][2]]; print("stated reference base disagrees:",bad)
