/* samtools depth -a on stdin -> per 100 kb: positions, total depth, positions in [lo,hi], zero-depth */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int c,char**v){long lo=atol(v[1]),hi=atol(v[2]);char n[64]="",m[64];long p,d,b=-1,N=0,D=0,K=0,Z=0;
while(scanf("%63s %ld %ld",m,&p,&d)==3){long w=(p-1)/100000;if(w!=b){if(b>=0)printf("%s\t%ld\t%ld\t%ld\t%ld\t%ld\n",n,b,N,D,K,Z);b=w;N=D=K=Z=0;strcpy(n,m);}N++;D+=d;if(d>=lo&&d<=hi)K++;if(!d)Z++;}
if(b>=0)printf("%s\t%ld\t%ld\t%ld\t%ld\t%ld\n",n,b,N,D,K,Z);}
