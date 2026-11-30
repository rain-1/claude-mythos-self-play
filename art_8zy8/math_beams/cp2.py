# exact / heuristic solver for MO 508108 (lighthouses with non-parallel blocking beams) via CP-SAT
# usage: cp2.py n mode(D|U) timelimit [workers] [hintfile] [maxm]   (cp.py + redundant constraints: corners, total count)
import sys, json, math, time
from ortools.sat.python import cp_model
from lb import LB
n=int(sys.argv[1]); mode=sys.argv[2]; tl=float(sys.argv[3]); wk=int(sys.argv[4]) if len(sys.argv)>4 else 4
P=[(x,y) for x in range(n) for y in range(n)]; idx={p:i for i,p in enumerate(P)}
M=cp_model.CpModel()
x=[M.NewBoolVar(f"x{i}") for i in range(len(P))]
y={}; out=[[] for _ in P]; inn=[[] for _ in P]; cov=[[] for _ in P]; dirs={}; tot=[]
for i,p in enumerate(P):
    for j,q in enumerate(P):
        if i==j: continue
        dx,dy=q[0]-p[0],q[1]-p[1]; g=math.gcd(abs(dx),abs(dy)); d=(dx//g,dy//g)
        v=M.NewBoolVar(f"y{i}_{j}"); y[i,j]=v; out[i].append(v); inn[j].append(v)
        if mode=='U' and (d[0]<0 or (d[0]==0 and d[1]<0)): dk=(-d[0],-d[1])
        else: dk=d
        dirs.setdefault(dk,[]).append(v); tot.append(g*v)
        for t in range(1,g+1):
            s=idx[(p[0]+t*d[0],p[1]+t*d[1])]; cov[s].append(v)
            if t<g: M.AddImplication(v,x[s].Not())
for i in range(len(P)):
    M.Add(sum(out[i])==x[i]); M.Add(sum(inn[i])==x[i]); M.AddBoolOr(cov[i])
for d,vs in dirs.items(): M.AddAtMostOne(vs)
M.Add(sum(tot)>=n*n)
for c in [(0,0),(0,n-1),(n-1,0),(n-1,n-1)]: M.Add(x[idx[c]]==1)
if len(sys.argv)>6: M.Add(sum(x)<=int(sys.argv[6]))
lb=LB(n,mode=='D')
if lb: M.Add(sum(x)>=lb)
M.Minimize(sum(x))
if len(sys.argv)>5 and sys.argv[5]!='-':
    h=json.load(open(sys.argv[5])); hs={(tuple(a),tuple(b)) for a,b in h['beams']}
    for (i,j),v in y.items(): M.AddHint(v,1 if (P[i],P[j]) in hs else 0)
S=cp_model.CpSolver(); S.parameters.max_time_in_seconds=tl; S.parameters.num_workers=wk
t=time.time(); st=S.Solve(M)
name=S.StatusName(st)
res={'n':n,'mode':mode,'status':name,'time':round(time.time()-t,1),'countLB':lb}
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    res['m']=int(S.ObjectiveValue()); res['bound']=S.BestObjectiveBound()
    res['beams']=[[P[i],P[j]] for (i,j),v in y.items() if S.Value(v)]
json.dump(res,open(f"sol2_{mode}{n}.json",'w'))
print(n,mode,name,res.get('m'),res.get('bound'),'countLB',lb,res['time'],flush=True)
