# enumerate ALL optimal configurations (directed version) for small n; usage: allopt.py n m [limit] [mode]
import sys, json, math
from ortools.sat.python import cp_model
n=int(sys.argv[1]); m=int(sys.argv[2]); lim=int(sys.argv[3]) if len(sys.argv)>3 else 10**6; mode=sys.argv[4] if len(sys.argv)>4 else 'D'
P=[(x,y) for x in range(n) for y in range(n)]; idx={p:i for i,p in enumerate(P)}
M=cp_model.CpModel(); x=[M.NewBoolVar(f"x{i}") for i in range(len(P))]
y={}; out=[[] for _ in P]; inn=[[] for _ in P]; cov=[[] for _ in P]; dirs={}
for i,p in enumerate(P):
    for j,q in enumerate(P):
        if i==j: continue
        dx,dy=q[0]-p[0],q[1]-p[1]; g=math.gcd(abs(dx),abs(dy)); d=(dx//g,dy//g)
        v=M.NewBoolVar(f"y{i}_{j}"); y[i,j]=v; out[i].append(v); inn[j].append(v)
        dk=(-d[0],-d[1]) if mode=='U' and (d[0]<0 or (d[0]==0 and d[1]<0)) else d
        dirs.setdefault(dk,[]).append(v)
        for t in range(1,g+1):
            s=idx[(p[0]+t*d[0],p[1]+t*d[1])]; cov[s].append(v)
            if t<g: M.AddImplication(v,x[s].Not())
for i in range(len(P)):
    M.Add(sum(out[i])==x[i]); M.Add(sum(inn[i])==x[i]); M.AddBoolOr(cov[i])
for d,vs in dirs.items(): M.AddAtMostOne(vs)
M.Add(sum(x)==m)
keys=list(y.keys()); vars_=[y[k] for k in keys]
T=[lambda p:(p[0],p[1]),lambda p:(n-1-p[1],p[0]),lambda p:(n-1-p[0],n-1-p[1]),lambda p:(p[1],n-1-p[0]),
   lambda p:(n-1-p[0],p[1]),lambda p:(p[0],n-1-p[1]),lambda p:(p[1],p[0]),lambda p:(n-1-p[1],n-1-p[0])]
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.c=0; s.all=[]; s.use={}; s.orb=set(); s.cyc={}; s.lh=[0]*len(P)
    def on_solution_callback(s):
        s.c+=1; B=[k for k,v in zip(keys,vars_) if s.Value(v)]
        for k in B: s.use[k]=s.use.get(k,0)+1; s.lh[k[0]]+=1
        seg=[(P[i],P[j]) for i,j in B]
        if s.c<=60000: s.all.append(seg)
        s.orb.add(min(tuple(sorted((t(a),t(b)) for a,b in seg)) for t in T))
        nxt=dict(B); seen=set(); cl=[]
        for a in nxt:
            if a in seen: continue
            L=0; b=a
            while b not in seen: seen.add(b); b=nxt[b]; L+=1
            cl.append(L)
        k=tuple(sorted(cl)); s.cyc[k]=s.cyc.get(k,0)+1
        if s.c>=lim: s.StopSearch()
S=cp_model.CpSolver(); S.parameters.enumerate_all_solutions=True; S.parameters.num_workers=1
cb=CB(); st=S.Solve(M,cb)
print(n,m,mode,'solutions',cb.c,'orbits',len(cb.orb),S.StatusName(st),'cycle types',sorted(cb.cyc.items(),key=lambda t:-t[1])[:8],flush=True)
json.dump({'n':n,'m':m,'count':cb.c,'orbits':len(cb.orb),'complete':S.StatusName(st)=='OPTIMAL','cycles':{str(k):v for k,v in cb.cyc.items()},
  'use':[[P[i],P[j],c] for (i,j),c in cb.use.items()],'lh':cb.lh,'reps':[list(o) for o in list(cb.orb)[:50]],'all':cb.all},open(f"enum_{mode}{n}.json",'w'))
