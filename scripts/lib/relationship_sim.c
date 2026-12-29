/* Simulate small closed cat colonies and ask: among pairs of cats whose DNA sharing
 * resembles the two real cats, what is the true relationship?
 * (approximate Bayesian computation; answers depend on the colony assumptions)
 * Usage: relationship_sim OBSERVED SEX1 SEX2 SEED SECONDS MINGAP MAXGAP MODE [SAME_MT]
 * OBSERVED = observed.txt from sharing_states.py; SEX = F or M; GAP = years cat 2 is younger than cat 1 (negative = older)
 * MODE 0 = random fathers, 1 = new dominant male each year, 2 = dominant male until he dies
 * SAME_MT 1 = keep only pairs with matching mitochondrial DNA
 * Prints one line per reasonably close pair: distance relationship
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
static uint64_t s; static inline uint64_t rn(void){s^=s<<13;s^=s>>7;s^=s<<17;return s*2685821657736338717ULL;}
static inline double u(void){return (rn()>>11)/9007199254740992.0;} static inline int ri(int n){return (int)(u()*n);}
/* 5 Mb loci; domestic cat recombination rates from Li et al. 2016 (G3 6(6):1607-1616, doi:10.1534/g3.116.028746):
 * autosomal maps 5,857 cM (female) and 3,415 cM (male) over 2,330 Mb (~2.51 and ~1.47 cM/Mb);
 * sex-averaged X outside PAR ~0.85 cM/Mb. Converted to per-interval crossover probability via Haldane's formula. */
static const int MB[19]={242,171,143,208,155,150,145,223,161,118,90,97,97,63,64,45,72,86,131};
enum{MAXC=400,ML=520}; static int L,A0,start[ML];
static double RF_AUTO_F, RF_AUTO_M, RF_X_F;
typedef struct{int dad,mom,sex,year,mt;uint8_t h[2][ML];}Cat; static Cat c[MAXC];
static double haldane(double morgans){return 0.5*(1.0-exp(-2.0*morgans));}
static void gamete(const Cat*p,uint8_t*o){int k=0;double r_auto=p->sex?RF_AUTO_F:RF_AUTO_M;for(int i=0;i<L;i++){
  if(start[i])k=ri(2);else if(u()<(i>=A0?RF_X_F:r_auto))k^=1;
  o[i]=p->h[k][i];} }
static void born(int i,int d,int m,int y){Cat*x=&c[i];x->dad=d;x->mom=m;x->mt=c[m].mt;x->year=y;x->sex=ri(2);
 gamete(&c[m],x->h[0]);gamete(&c[d],x->h[1]);
 /* father's X (stored in h[0]) goes whole to daughters; sons have no second X */
 for(int l=A0;l<L;l++)x->h[1][l]=x->sex?c[d].h[0][l]:255;
}
static int full(int a,int b){return c[a].dad>=0&&c[a].dad==c[b].dad&&c[a].mom==c[b].mom;}
static int half(int a,int b){return c[a].dad>=0&&c[b].dad>=0&&!full(a,b)&&(c[a].dad==c[b].dad||c[a].mom==c[b].mom);}
static int is_gp(int gp,int gc){int m=c[gc].mom,d=c[gc].dad;return (m>=0&&(c[m].mom==gp||c[m].dad==gp))||(d>=0&&(c[d].mom==gp||c[d].dad==gp));}
static const char*rel(int v,int m){
 if(c[m].mom==v||c[m].dad==v||c[v].mom==m||c[v].dad==m)return "parent_child";
 if(full(v,m))return "full_sibling";
 if(c[m].mom==c[v].mom)return "half_sibling_same_mother";
 if(c[m].dad==c[v].dad)return "half_sibling_same_father";
 if(is_gp(v,m)||is_gp(m,v))return "grandparent_grandchild";
 if(full(v,c[m].mom)||full(v,c[m].dad)||(c[v].dad>=0&&(full(m,c[v].mom)||full(m,c[v].dad))))return "full_aunt_uncle";
 if(half(v,c[m].mom)||half(v,c[m].dad)||half(m,c[v].mom)||half(m,c[v].dad))return "half_aunt_uncle";
 return "other_relative";}
int main(int ac,char**av){
 if(ac<9){fprintf(stderr,"usage: see top of relationship_sim.c\n");return 2;}
 double O[2][2][3],OX,OS[5]={0};int has_segs=1;FILE*of=fopen(av[1],"r");if(!of){perror(av[1]);return 1;}
 for(int i=0;i<12;i++)if(fscanf(of,"%lf",&O[i/6][i/3%2][i%3])!=1){fprintf(stderr,"bad observed file\n");return 1;}
 if(fscanf(of,"%lf",&OX)!=1)OX=-1;
 for(int i=0;i<5;i++)if(fscanf(of,"%lf",&OS[i])!=1){has_segs=0;break;}
 fclose(of);
 int s1=av[2][0]=='F',s2=av[3][0]=='F';av+=3;ac-=3;
 s=atoll(av[1])*7919+12345;double T=atof(av[2]);int g0=atoi(av[3]),g1=atoi(av[4]),mode=atoi(av[5]),needmt=ac>6?atoi(av[6]):0;
 for(int k=0;k<19;k++){if(k==18)A0=L;for(int j=0;j<MB[k]/5;j++){start[L]=j==0;L++;}}
 RF_AUTO_F=haldane(5.0*(5857.0/2330.0)/100.0);
 RF_AUTO_M=haldane(5.0*(3415.0/2330.0)/100.0);
 RF_X_F=haldane(5.0*0.85/100.0);
 /* O = observed window fractions: [cat 1 inbred][cat 2 inbred][haplotypes shared] */
 for(int i=0;i<50;i++)rn(); time_t t0=time(0); long tot[8]={0};
 const char*N[8]={"parent_child","full_sibling","half_sibling_same_mother","half_sibling_same_father","grandparent_grandchild","full_aunt_uncle","half_aunt_uncle","other_relative"};
 while(time(0)-t0<T){
  int nf=2+ri(4),n=0,yrs=6+ri(7),cap=6+ri(19); double surv=1+u()*3;
  for(;n<nf;n++){c[n].dad=c[n].mom=-1-n;c[n].year=0;c[n].mt=ri(8); /* unrelated founders match by chance ~12% (Grahn 2011) */c[n].sex=n==0?0:n==1?1:ri(2);for(int l=0;l<L;l++){c[n].h[0][l]=2*n;c[n].h[1][l]=(l>=A0&&!c[n].sex)?255:2*n+1;}}
  /* sex 1 = female */
  int boss=-1; char alive[MAXC];memset(alive,1,sizeof alive);
  for(int y=1;y<=yrs;y++){int M[MAXC],F[MAXC],nm=0,nfm=0,n0=n,pop=0;
   for(int i=0;i<n0;i++){if(alive[i]&&(y-c[i].year>9||u()<.1))alive[i]=0;if(!alive[i])continue;pop++;if(y-c[i].year<1)continue;if(c[i].sex)F[nfm++]=i;else M[nm++]=i;}
   if(!nm||!nfm)break; if(mode<2||boss<0||!alive[boss])boss=M[ri(nm)];
   for(int f=0;f<nfm;f++){int d=mode?boss:M[ri(nm)];int k=(int)(surv+u());while(k-->0&&pop<cap&&n<MAXC){born(n++,d,F[f],y);pop++;}}
  }
  for(int v=0;v<n;v++)if(c[v].sex==s1&&c[v].dad>=0)for(int m=0;m<n;m++){int g=c[m].year-c[v].year;if(c[m].sex!=s2||c[m].dad<0||g<g0||g>g1||m==v)continue;
   const char*r=rel(v,m);for(int k=0;k<8;k++)if(r==N[k]||!strcmp(r,N[k]))tot[k]++;
   int q[2][2][3]={{{0}}},seg[5]={0},psh0=0,pshp=0,psh2=0,pr1=0,pr2=0;
   for(int l=0;l<A0;l++){if(start[l])psh0=pshp=psh2=pr1=pr2=0;
    int a=c[v].h[0][l],b=c[v].h[1][l],x=c[m].h[0][l],z=c[m].h[1][l],iv=a==b,im=x==z,sh;
    if(iv&&im)sh=a==x?2:0;else if(iv)sh=(a==x||a==z);else if(im)sh=(a==x||b==x);else sh=(a==x||a==z)+(b==x||b==z);
    q[iv][im][sh]++;
    int sh0=(sh==0),shp=(sh>0),sh2=(sh==2);
    if(sh0&&!psh0)seg[0]++;if(shp&&!pshp)seg[1]++;if(sh2&&!psh2)seg[2]++;
    if(iv&&!pr1)seg[3]++;if(im&&!pr2)seg[4]++;
    psh0=sh0;pshp=shp;psh2=sh2;pr1=iv;pr2=im;}
   double D=0;for(int i=0;i<2;i++)for(int j=0;j<2;j++)for(int k=0;k<3;k++){double e=q[i][j][k]/(double)A0-O[i][j][k];D+=e*e;}
   if(has_segs)for(int k=0;k<5;k++){double e=(seg[k]-OS[k])/100.0;D+=0.5*e*e;}
   if(s1!=s2&&OX>=0){int f=s1?v:m,b=s1?m:v,xs=0;for(int l=A0;l<L;l++)xs+=c[b].h[0][l]==c[f].h[0][l]||c[b].h[0][l]==c[f].h[1][l];
   double e=xs/(double)(L-A0)-OX; D+=.05*e*e;} /* X is one chromosome, so noisy: low weight */
   D=sqrt(D); if(D<.2&&(!needmt||c[v].mt==c[m].mt))printf("%.4f %s\n",D,r);}
 }
 for(int k=0;k<8;k++)printf("TOTAL %s %ld\n",N[k],tot[k]);}
