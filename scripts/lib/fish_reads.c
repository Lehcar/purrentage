/* Keep interleaved read pairs that resemble target sequences.
 * Usage: gzip -dc reads.fastq.gz | fish_reads targets.fa > kept.fastq
 * A pair is kept if its two reads contain >= 3 exact 25-mers of a target (either strand). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define K 25
#define TB 22
static uint64_t *tab; static uint8_t *bl; static int8_t code[256]; static size_t ntab;
static const uint64_t MASK=(1ULL<<(2*K))-1;
static inline uint64_t hs(uint64_t x){x*=0x9E3779B97F4A7C15ULL;return x^(x>>29);}
static void add(uint64_t k){uint64_t h=hs(k);uint32_t b=h&((1<<24)-1);bl[b>>3]|=1<<(b&7);uint32_t i=(h>>30)&((1<<TB)-1);
  while(tab[i]&&tab[i]!=k+1)i=(i+1)&((1<<TB)-1);
  if(!tab[i]){if(++ntab>(1UL<<(TB-2))*3){fprintf(stderr,"Target k-mer table full (too many target bases)\n");exit(1);}tab[i]=k+1;}}
static inline int has(uint64_t k){uint64_t h=hs(k);uint32_t b=h&((1<<24)-1);if(!(bl[b>>3]>>(b&7)&1))return 0;uint32_t i=(h>>30)&((1<<TB)-1);while(tab[i]){if(tab[i]==k+1)return 1;i=(i+1)&((1<<TB)-1);}return 0;}
static int scan(const char*s,int len,int insert){uint64_t f=0,r=0;int n=0,hit=0;for(int i=0;i<len;i++){int c=code[(uint8_t)s[i]];if(c<0){n=0;f=r=0;continue;}
  f=((f<<2)|c)&MASK;r=(r>>2)|((uint64_t)(3-c)<<(2*(K-1)));if(++n>=K){uint64_t k=f<r?f:r;if(insert)add(k);else if(has(k)&&++hit>=3)return hit;}}return hit;}
/* names of the two reads of a pair match up to a space or a /1 /2 ending */
static int same_name(const char*a,const char*b){size_t n=strcspn(a," /\t\n");return n==strcspn(b," /\t\n")&&!strncmp(a,b,n);}
int main(int ac,char**av){if(ac<2){fprintf(stderr,"usage: %s targets.fa < reads.fastq > kept.fastq\n",av[0]);return 2;}
 tab=calloc(1<<TB,8);bl=calloc(1<<21,1);if(!tab||!bl){fprintf(stderr,"out of memory\n");return 1;}
 memset(code,-1,256);code['A']=code['a']=0;code['C']=code['c']=1;code['G']=code['g']=2;code['T']=code['t']=3;
 FILE*t=fopen(av[1],"r");if(!t){perror(av[1]);return 1;}char*l=0;size_t c=0;ssize_t n;while((n=getline(&l,&c,t))>0)if(l[0]!='>')scan(l,n-1,1);fclose(t);
 static char ibuf[1<<22];setvbuf(stdin,ibuf,_IOFBF,sizeof ibuf);
 char*q[8]={0};size_t cap[8]={0};ssize_t len[8];long pairs=0,kept=0,bases=0;int bad=0;
 for(;;){int i=0;for(;i<8;i++)if((len[i]=getline(&q[i],&cap[i],stdin))<=0)break;if(i==0)break;
  if(i==8&&!same_name(q[0],q[4])){fprintf(stderr,"Reads are not interleaved pairs (read 1 then read 2): %.60s\n",q[0]);return 1;}
  if(i<8||q[0][0]!='@'||q[4][0]!='@'||len[1]!=len[3]||len[5]!=len[7]){bad=1;break;}
  pairs++;bases+=len[1]+len[5]-2;int h=scan(q[1],len[1]-1,0);if(h<3)h+=scan(q[5],len[5]-1,0);
  if(h>=3){kept++;for(int j=0;j<8;j++)fwrite(q[j],1,len[j],stdout);}}
 fprintf(stderr,"pairs %ld bases %ld kept %ld %s\n",pairs,bases,kept,bad?"MALFORMED INPUT":"format ok");return bad;}
