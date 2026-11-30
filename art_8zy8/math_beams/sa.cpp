// Simulated annealing for MO 508108 (directed bearings).  State: a fixed-point-free permutation on the lighthouse set.
// usage: sa n iters seed [A1=6] [T0=0.8] [T1=0.08] [init.txt|-] [DM=2.5]      prints best valid m and writes sa_n.txt (beams "ax ay bx by")
#include <bits/stdc++.h>
using namespace std;
int n,N; double DM=2.5; vector<int> nxt,prv,thr,dcnt,LH,posL; long U=0,B=0,D=0,m=0;
static inline int gcd_(int a,int b){a=abs(a);b=abs(b);while(b){int t=a%b;a=b;b=t;}return a;}
inline int dirid(int dx,int dy){return (dx+n)*(2*n+1)+(dy+n);}
void beam(int a,int b,int s){
    int ax=a/n,ay=a%n,bx=b/n,by=b%n,dx=bx-ax,dy=by-ay,g=gcd_(dx,dy);dx/=g;dy/=g;
    int id=dirid(dx,dy);
    if(s>0){ if(dcnt[id]>=1) D++; dcnt[id]++; } else { dcnt[id]--; if(dcnt[id]>=1) D--; }
    int x=ax,y=ay;
    for(int t=1;t<g;t++){ x+=dx;y+=dy; int q=x*n+y;
        if(nxt[q]>=0){ B+=s; thr[q]+=s; }
        else { if(s>0){ if(thr[q]==0) U--; thr[q]++; } else { thr[q]--; if(thr[q]==0) U++; } } }
}
void on(int p){ // p becomes a lighthouse (links set by caller)
    if(thr[p]==0) U--; B+=thr[p]; posL[p]=LH.size(); LH.push_back(p); m++; }
void off(int p){ B-=thr[p]; if(thr[p]==0) U++; int i=posL[p]; int l=LH.back(); LH[i]=l; posL[l]=i; LH.pop_back(); posL[p]=-1; m--; nxt[p]=prv[p]=-1; }
void ins(int p,int a){ int b=nxt[a]; beam(a,b,-1); on(p); nxt[a]=p;prv[p]=a;nxt[p]=b;prv[b]=p; beam(a,p,1); beam(p,b,1); }
void del(int p){ int a=prv[p],b=nxt[p]; beam(a,p,-1); beam(p,b,-1); off(p); nxt[a]=b;prv[b]=a; beam(a,b,1); }
void crs(int a,int c){ int b=nxt[a],d=nxt[c]; beam(a,b,-1); beam(c,d,-1); nxt[a]=d;prv[d]=a;nxt[c]=b;prv[b]=c; beam(a,d,1); beam(c,b,1); }
int main(int argc,char**argv){
    n=atoi(argv[1]); long iters=atol(argv[2]); unsigned seed=atoi(argv[3]); double A1=argc>4?atof(argv[4]):6.0,A=1.5,T0=argc>5?atof(argv[5]):0.8,T1=argc>6?atof(argv[6]):0.08;
    if(argc>8) DM=atof(argv[8]);
    N=n*n; nxt.assign(N,-1);prv.assign(N,-1);thr.assign(N,0);posL.assign(N,-1);dcnt.assign((2*n+1)*(2*n+1),0); U=N;
    mt19937_64 rng(seed); auto rnd=[&](int k){return (int)(rng()%k);}; auto uni=[&](){return (rng()>>11)*(1.0/9007199254740992.0);};
    vector<pair<int,int>> init;
    if(argc>7 && string(argv[7])!="-"){ ifstream f(argv[7]); int a,b,c,d; while(f>>a>>b>>c>>d) init.push_back({a*n+b,c*n+d}); }
    else { int c[4]={0,(n-1)*n,(n-1)*n+n-1,n-1}; for(int i=0;i<4;i++) init.push_back({c[i],c[(i+1)%4]}); }
    for(auto&e:init){ on(e.first); } for(auto&e:init){ nxt[e.first]=e.second; prv[e.second]=e.first; } for(auto&e:init) beam(e.first,e.second,1);
    long best=1e9; vector<pair<int,int>> bestS; auto E=[&](){return (double)m+A*(U+B)+DM*A*D;};
    double e=E();
    for(long it=0;it<iters;it++){
        double fr=(double)it/iters; double T=T0*pow(T1/T0,fr); A=1.5+(A1-1.5)*min(1.0,fr*1.25); e=E(); int mv=rnd(10); double e2; 
        if(mv<3){ int p=rnd(N); if(nxt[p]>=0) continue; int a=LH[rnd(LH.size())]; ins(p,a); e2=E();
            if(e2<=e||uni()<exp((e-e2)/T)) e=e2; else del(p); }
        else if(mv<5){ if(m<=3) continue; int p=LH[rnd(LH.size())]; int a=prv[p],b=nxt[p]; if(a==b) continue; del(p); e2=E();
            if(e2<=e||uni()<exp((e-e2)/T)) e=e2; else ins(p,a); }
        else if(mv<7){ int a=LH[rnd(LH.size())],c=LH[rnd(LH.size())]; if(a==c) continue; int b=nxt[a],d=nxt[c]; if(d==a||b==c) continue; crs(a,c); e2=E();
            if(e2<=e||uni()<exp((e-e2)/T)) e=e2; else crs(a,c); }
        else { int p=LH[rnd(LH.size())]; int q; if(mv<9){ int x=p/n+rnd(3)-1,y=p%n+rnd(3)-1; if(x<0||y<0||x>=n||y>=n) continue; q=x*n+y; } else q=rnd(N);
            if(nxt[q]>=0) continue; int a=prv[p],b=nxt[p]; if(a==b) continue;
            del(p); ins(q,a); e2=E();
            if(e2<=e||uni()<exp((e-e2)/T)) e=e2; else { del(q); ins(p,a); } }
        if(U+B+D==0 && m<best){ best=m; bestS.clear(); for(int p:LH) bestS.push_back({p,nxt[p]}); }
    }
    printf("%d seed %u best %ld final m=%ld U=%ld B=%ld D=%ld\n",n,seed,best,m,U,B,D);
    if(best<1e9){ char fn[64]; sprintf(fn,"sa_%d_%u.txt",n,seed); FILE*f=fopen(fn,"w"); for(auto&e:bestS) fprintf(f,"%d %d %d %d\n",e.first/n,e.first%n,e.second/n,e.second%n); fclose(f);} 
}
