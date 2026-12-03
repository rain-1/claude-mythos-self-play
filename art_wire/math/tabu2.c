// tabu2.c — structured search: K/2 orbits {x, s(x)} in [1,N], no 3-term AP.
// mode T d : s(x)=x+d, x in [1,N-d]      mode R 0 : s(x)=N+1-x, x in [1,N/2]
// usage: tabu2 N K mode d seed maxiter
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MX 4096
int N,K,H,d,L,in[MX],c[MX],set[MX],tabu[MX],rep[MX]; char mode;
unsigned long long s; static inline unsigned rnd(){s^=s<<13;s^=s>>7;s^=s<<17;return (unsigned)(s>>11);}
static inline int sig(int x){return mode=='T'?x+d:N+1-x;}
static void upd(int x,int dl){ for(int i=0;i<K;i++){int a=set[i]; if(a<0||a==x)continue; int t=2*a-x; if(t>=1&&t<=N)c[t]+=dl; t=2*x-a; if(t>=1&&t<=N)c[t]+=dl; if(((a+x)&1)==0)c[(a+x)/2]+=dl;}}
static void add(int x,int slot){upd(x,1);in[x]=1;set[slot]=x;}
static void del(int slot){int x=set[slot];set[slot]=-1;in[x]=0;upd(x,-1);}
static inline int third(int x,int y){int n=0,t=2*x-y; if(t>=1&&t<=N&&in[t])n++; t=2*y-x; if(t>=1&&t<=N&&in[t])n++; if(((x+y)&1)==0&&in[(x+y)/2])n++; return n;}
int main(int ac,char**v){ N=atoi(v[1]);K=atoi(v[2]);mode=v[3][0];d=atoi(v[4]);s=atoll(v[5])*2654435761ULL+88172645463325252ULL; long long maxit=atoll(v[6]);
  H=K/2; L=(mode=='T')?N-d:N/2; for(int i=0;i<K;i++)set[i]=-1;
  int k=0; while(k<H){int x=1+rnd()%L; if(in[x]||in[sig(x)]||sig(x)==x)continue; if(mode=='T'&&x>d&&0)continue; add(x,2*k); add(sig(x),2*k+1); rep[k]=x; k++;}
  long long cost=0; for(int i=0;i<K;i++)cost+=c[set[i]]; cost/=3; long long best=cost;
  for(long long it=1;it<=maxit&&cost>0;it++){
    int bd=1<<30,bi=-1,bx=-1,nb=0;
    for(int i=0;i<H;i++){int e=set[2*i],f=set[2*i+1]; if(c[e]==0&&c[f]==0)continue;
      int ce=c[e]; del(2*i); int cf=c[f]; del(2*i+1); int rem=ce+cf; // APs destroyed
      for(int x=1;x<=L;x++){int y=sig(x); if(in[x]||in[y]||x==y)continue; if(x==e)continue;
        int dd=c[x]+c[y]+third(x,y)-rem;
        if(tabu[x]>it && cost+dd>=best)continue;
        if(dd<bd){bd=dd;bi=i;bx=x;nb=1;} else if(dd==bd){nb++; if(rnd()%nb==0){bi=i;bx=x;}}
      }
      add(e,2*i); add(f,2*i+1);
    }
    if(bi<0)continue;
    int e=set[2*bi]; if(mode=='T'&&0){} tabu[rep[bi]]=it+5+rnd()%8; del(2*bi); del(2*bi+1); add(bx,2*bi); add(sig(bx),2*bi+1); rep[bi]=bx; cost+=bd; if(cost<best)best=cost;
  }
  if(cost==0){printf("FOUND N=%d K=%d mode=%c d=%d:",N,K,mode,d);for(int x=1;x<=N;x++)if(in[x])printf(" %d",x);printf("\n");}
  else printf("fail N=%d K=%d mode=%c d=%d best=%lld\n",N,K,mode,d,best);
}
