// tabu.c — look for a K-subset of [1,N] with no 3-term AP (min-conflicts tabu search).
// usage: tabu N K seed maxiter [initfile]   prints the set if found.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MX 2048
int N,K,in[MX],c[MX],set[MX],tabu[MX];
unsigned long long s; static inline unsigned rnd(){s^=s<<13;s^=s>>7;s^=s<<17;return (unsigned)(s>>11);}
static void upd(int x,int d){ // x toggled (not counted in set[] during call)
  for(int i=0;i<K;i++){int a=set[i]; if(a==x||a<0)continue; int t=2*a-x; if(t>=1&&t<=N)c[t]+=d; t=2*x-a; if(t>=1&&t<=N)c[t]+=d; if(((a+x)&1)==0)c[(a+x)/2]+=d;}
}
int main(int ac,char**v){ N=atoi(v[1]);K=atoi(v[2]);s=atoll(v[3])*2654435761ULL+88172645463325252ULL; long long maxit=atoll(v[4]);
  memset(in,0,sizeof in); memset(c,0,sizeof c); int k=0;
  for(int i=0;i<K;i++)set[i]=-1;
  if(ac>5){FILE*f=fopen(v[5],"r");int x;while(k<K&&fscanf(f,"%d",&x)==1){if(x>=1&&x<=N&&!in[x]){upd(x,1);in[x]=1;set[k++]=x;}}fclose(f);}
  while(k<K){int x=1+rnd()%N; if(in[x])continue; upd(x,1); in[x]=1; set[k++]=x;}
  long long cost=0; for(int i=0;i<K;i++)cost+=c[set[i]]; cost/=3; long long best=cost;
  for(long long it=1;it<=maxit&&cost>0;it++){
    int bd=1<<30,be=-1,bx=-1,nb=0;
    for(int i=0;i<K;i++){int e=set[i]; if(c[e]==0)continue;
      for(int x=1;x<=N;x++){ if(in[x])continue;
        int d=c[x]-c[e]; // correction: APs containing both e and x
        int t=2*e-x; if(t>=1&&t<=N&&in[t])d--; t=2*x-e; if(t>=1&&t<=N&&in[t])d--; if(((e+x)&1)==0&&in[(e+x)/2])d--;
        if(tabu[x]>it && cost+d>=best) continue;
        if(d<bd){bd=d;be=i;bx=x;nb=1;} else if(d==bd){nb++; if(rnd()%nb==0){be=i;bx=x;}}
      }}
    if(be<0)continue;
    int e=set[be]; set[be]=-1; in[e]=0; upd(e,-1); upd(bx,1); in[bx]=1; set[be]=bx; cost+=bd; tabu[e]=it+6+rnd()%10;
    if(cost<best)best=cost;
  }
  if(cost==0){int a[MX],m=0;for(int x=1;x<=N;x++)if(in[x])a[m++]=x; printf("FOUND N=%d K=%d:",N,K);for(int i=0;i<m;i++)printf(" %d",a[i]);printf("\n");}
  else printf("fail N=%d K=%d best=%lld\n",N,K,best);
}
