"""Compare mitochondrial DNA between sorted BAMs aligned to chrMx.fa.
Usage: mt_compare.py CAT1 CAT2     (run in the folder with CAT1.bam, CAT2.bam, chrMx.fa)
Reads: fish_reads output from the raw FASTQs, aligned with
  minimap2 -ax sr chrMx.fa kept.fastq   (chrMx.fa = felCat9 chrM plus its first 400 bases again, as it is circular)
keeping proper pairs, primary alignments, NM<=12, at least 100 aligned bases.
A position counts only if each cat has >= 8 reads and >= 70% agree. Nuclear copies cause the mixed positions.
"""
import subprocess,sys,re
def pile(b):
    o=subprocess.run(["samtools","mpileup","-aa","-B","-d","100000","-q","0","-Q","25","-f","chrMx.fa",b],capture_output=True,text=True).stdout
    r={}
    for l in o.splitlines():
        f=l.split("\t"); p=int(f[1]); s=re.sub(r"\^.","",f[4]).replace("$",""); ind={}
        out="";i=0
        while i<len(s):
            if s[i] in "+-":
                m=re.match(r"\d+",s[i+1:]); n=int(m.group()); k=s[i]+s[i+1+len(m.group()):i+1+len(m.group())+n].upper(); ind[k]=ind.get(k,0)+1; i+=1+len(m.group())+n
            else: out+=s[i]; i+=1
        c={b:0 for b in "ACGT"}
        for ch in out:
            if ch in ".,": c[f[2].upper()]=c.get(f[2].upper(),0)+1
            elif ch.upper() in c: c[ch.upper()]+=1
        r[p]=(f[2].upper(),c,ind)
    return r
R={n:pile(n+".bam") for n in sys.argv[1:]}
def maj(x):
    r,c,i=x; t=sum(c.values()); b=max(c,key=c.get); return (b,c[b]/t,t) if t>=8 else ("N",0,t)
N=sys.argv[1:]
for a in range(len(N)):
    for b in range(a+1,len(N)):
        cmpd=diff=0;L=[]
        for p in range(1,17010):
            x,y=maj(R[N[a]][p]),maj(R[N[b]][p])
            if x[1]>=.7 and y[1]>=.7:
                cmpd+=1
                if x[0]!=y[0]: diff+=1;L.append(f"{p}:{x[0]}{x[1]:.2f}({x[2]})/{y[0]}{y[1]:.2f}({y[2]})")
        print(N[a],N[b],"compared",cmpd,"different",diff,L[:80])
for n in N:
    m=[maj(R[n][p]) for p in range(1,17010)]
    print(n,"vs reference: differ",sum(m[p-1][1]>=.7 and m[p-1][0]!=R[n][p][0] for p in range(1,17010)),"mixed (<70%)",sum(0<x[1]<.7 for x in m),"low",sum(x[0]=="N" for x in m))
print("sites where allele fractions differ by >0.4 (possible nuclear copies), any mixture:")
for p in range(1,17010):
    a,b=R[N[0]][p][1],R[N[1]][p][1]; ta,tb=sum(a.values()),sum(b.values())
    if ta>=10 and tb>=10:
        d=max(abs(a[x]/ta-b[x]/tb) for x in "ACGT")
        if d>.4: print(p,R[N[0]][p][0],a,b)
