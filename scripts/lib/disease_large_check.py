"""Read depth inside large published deletions/duplications vs. flanks. Usage: disease_large_check.py PANEL_DIR
A deletion on both copies shows as inside depth near 0; on one copy, about half the flanks. Uneven coverage can mimic either."""
import json,re,subprocess,urllib.request
B={"LIX1 spinal muscular atrophy (140 kb deletion)":("A1",158510559,158648551),"GBE1 glycogen storage disease IV (37 kb deletion/insertion)":("C2",34574435,34612034),"COL5A1 Ehlers-Danlos (34 kb deletion)":("D4",93561989,93595728),"LYST Chediak-Higashi (19 kb duplication)":("D2",13064245,13083649),"KIT salmiak (95 kb deletion)":("B1",161142880,161237957),"ARHGAP36 orange (5 kb deletion, felCat9 coords)":("X",110432079,110437152)}
CHR=dict(zip("A1 A2 A3 B1 B2 B3 B4 C1 C2 D1 D2 D3 D4 E1 E2 E3 F1 F2 X".split(),range(58368,58387)))
import os,sys,config; D=sys.argv[1]; BIG=os.path.join(D,'large_flanks.fa')
import gene_check as gc
if not os.path.exists(BIG):
    fa="";
    for n,(c,s,e) in B.items():
        if "felCat9" in n: continue
        for t,p in (("s",s),("e",e)):
            a,b=(p-1500,p-200) if t=="s" else (p+200,p+1500)
            d=json.load(urllib.request.urlopen(f"https://api.genome.ucsc.edu/getData/sequence?genome=GCF_018350175.1;chrom=NC_0{CHR[c]}.1;start={a};end={b}",timeout=60))["dna"]; fa+=f">{c}_{s}_{t}\n{d.upper()}\n"
    with open(BIG+".part","w") as fh: fh.write(fa)
    os.replace(BIG+".part", BIG)
paf=subprocess.run(["minimap2","-x","asm10","-I","1G","--secondary=no",os.path.join(config.REF,"felCat9.fa"),BIG],capture_output=True,text=True,check=True).stdout
M={}
for l in paf.splitlines():
    f=l.split("\t"); k=f[0]
    if f[5]=="chr"+k.split("_")[0] and int(f[9])>M.get(k,(0,))[0]: M[k]=(int(f[9]),int(f[7]),int(f[8]))
def depth(cat,c,s,e):
    t=n=0
    s=max(1,s)
    if e<s: return 0.0
    for r in gc.records(cat,c,s,e):
        a,b=max(r["pos"],s),min(r["end"],e)
        if b>=a: t+=r["dp"]*(b-a+1); n+=b-a+1
    return t/max(n,1)
for n,(c,s,e) in B.items():
    if "felCat9" in n: S,E=s,e
    else:
        k=f"{c}_{s}_"; 
        if k+"s" not in M or k+"e" not in M: print(n,"unmapped",M.get(k+"s"),M.get(k+"e")); continue
        x=sorted((M[k+"s"][1:],M[k+"e"][1:])); S,E=x[0][1]+200,x[1][0]-200
    w=E-S
    if w<=0: print(n,"invalid mapped span",S,E); continue
    print(n,f"{c}:{S}-{E} ({w:,} bp)",*[f"{cat}: inside {depth(cat,c,S,E):.1f}x, flanks {depth(cat,c,S-w-5000,S-3000):.1f}x / {depth(cat,c,E+3000,E+w+5000):.1f}x;" for cat in gc.CATS])
