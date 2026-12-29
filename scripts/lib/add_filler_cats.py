"""KING needs more than a handful of samples before it will run --ibdseg. Add simulated cats as filler and as controls.
Usage: add_filler_cats.py IN_PREFIX OUT_PREFIX EVERY_NTH OFFSET SEED
Fillers: F1-F12 unrelated; Mum x Dad -> SibA, SibB (full siblings); Dad x F1 -> HalfC (half sibling of SibA/SibB)."""
import random,sys
import config
if sys.version_info<(3,9): sys.exit('Python 3.9 or newer is needed')
I,O,N,OFF,SEED=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); random.seed(SEED)
bim=[l for i,l in enumerate(open(I+".bim")) if i%N==OFF]; raw=open(I+".bed","rb").read()[3:][OFF::N]; n=len(bim); assert n==len(raw)
ch=[l.split("\t",1)[0] for l in bim]; pos=[int(l.split("\t")[3]) for l in bim]
hap=lambda:bytes(1 if x<102 else 0 for x in random.randbytes(n))   # variant frequency 0.4
def gam(p):
    o=bytearray(n); k=random.getrandbits(1); st=0
    for i in range(1,n+1):
        if i==n or ch[i]!=ch[i-1] or random.random()<(pos[i]-pos[i-1])*1.9e-8:   # ~1.9 cM/Mb sex-averaged (Li et al. 2016)
            o[st:i]=p[k][st:i]; st=i
            if i<n: k=random.getrandbits(1) if ch[i]!=ch[i-1] else 1-k
    return bytes(o)
S={f"F{i}":(hap(),hap()) for i in range(1,13)}; S["Mum"]=(hap(),hap()); S["Dad"]=(hap(),hap())
for c,(a,b) in {"SibA":("Mum","Dad"),"SibB":("Mum","Dad"),"HalfC":("F1","Dad")}.items(): S[c]=(gam(S[a]),gam(S[b]))
names=list(S); code=(3,2,0); G=[bytes(map(lambda a,b:code[a+b],*S[x])) for x in names]
allg=[bytes(x&3 for x in raw),bytes(x>>2&3 for x in raw)]+G
with open(O+".bed","wb") as f:
    f.write(b"\x6c\x1b\x01"); cols=[]
    for j in range(0,len(allg),4):
        q=allg[j:j+4]+[bytes(n)]*(4-len(allg[j:j+4])); cols.append(bytes(a|b<<2|c<<4|d<<6 for a,b,c,d in zip(*q)))
    out=bytearray(n*len(cols))
    for j,c in enumerate(cols): out[j::len(cols)]=c
    f.write(out)
open(O+".bim","w").writelines(bim)
open(O+".fam","w").writelines(f"{x} {x} 0 0 {1 if x=='Dad' or config.SEX.get(x)=='M' else 2} -9\n" for x in config.NAMES+names); print(n,"sites",len(allg),"cats")
