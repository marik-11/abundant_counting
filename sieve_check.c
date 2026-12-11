#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
int main(int c,char**v){ u64 N=strtoull(v[1],0,10); int C=atoi(v[2]); u64*s=calloc(N+1,8); for(u64 d=1;d<=N;d++)for(u64 m=d;m<=N;m+=d)s[m]+=d; u64 ab=0; for(u64 n=1;n<=N;n++) if(s[n]>(u64)C*n)ab++; printf("N=%llu c=%d count=%llu\n",N,C,ab); }
