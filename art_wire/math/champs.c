// champs.c — enumerate ALL champions: n-subsets of [1,N], N=m(n), 3-AP-free, containing 1 and N.
// pruning oracle: r3 table (OEIS A003002, b-file by Cariboni). usage: champs nmin nmax
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int r3[400], NN, n, forb[400], sel[100], cnt; long long found, nodes; FILE*out;
static void dfs(int p){ // decide position p (1-based), positions <p decided
  nodes++;
  if(cnt==n){ if(sel[cnt-1]==NN){found++; fprintf(out,"%d:",n); for(int i=0;i<n;i++)fprintf(out," %d",sel[i]); fprintf(out,"\n");} return;}
  if(p>NN) return;
  // remaining positions p..NN : at most r3[NN-p+1]
  if(cnt + r3[NN-p+1] < n) return;
  // try include p
  if(!forb[p]){
    int k=0, added[100];
    for(int i=0;i<cnt;i++){int t=2*p-sel[i]; if(t<=NN){forb[t]++; added[k++]=t;}}
    sel[cnt++]=p; dfs(p+1); cnt--;
    for(int i=0;i<k;i++)forb[added[i]]--;
  }
  if(p>1 && p<NN) dfs(p+1);
}
int main(int c,char**v){
  FILE*f=fopen("b003002.txt","r"); int a,b; while(fscanf(f,"%d %d",&a,&b)==2) r3[a]=b; fclose(f);
  int n0=atoi(v[1]), n1=atoi(v[2]); out=stdout;
  for(n=n0;n<=n1;n++){ NN=0; for(int N=1;N<=211;N++) if(r3[N]==n){NN=N;break;} if(!NN)break;
    found=0; nodes=0; cnt=0; memset(forb,0,sizeof forb); dfs(1);
    fprintf(stderr,"n=%d N=%d champions=%lld nodes=%lld\n",n,NN,found,nodes); fflush(stdout);}
}
