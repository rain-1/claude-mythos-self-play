# collect exact values + best annealed configurations -> table.json, best_n.txt, markdown rows
import json,glob,re,shutil,sys
from lb import LB
from verify import check,load
exact={2:4,3:6,4:8,5:10,6:12,7:17,8:20}; T={}; md=[]
best={}
for fn in glob.glob('sa_*_*.txt'):
    if 'log' in fn: continue
    n=int(fn.split('_')[1]); n_,B=load(fn,n); ok,msg=check(n,B)
    assert ok,(fn,msg)
    if n not in best or len(B)<best[n][0]: best[n]=(len(B),fn)
for fn in glob.glob('sol_D*.json'):
    d=json.load(open(fn))
    if 'beams' not in d or d['n'] in exact: continue
    n=d['n']; B=[(tuple(a),tuple(b)) for a,b in d['beams']]; ok,msg=check(n,B); assert ok
    if n not in best or len(B)<best[n][0]:
        tmp=f'cpsat_{n}.txt'; open(tmp,'w').write(''.join(f'{a[0]} {a[1]} {b[0]} {b[1]}\n' for a,b in B)); best[n]=(len(B),tmp)
for n in sorted(set(exact)|set(best)):
    if n in exact: T[n]=[exact[n],'exact',LB(n)]
    else:
        T[n]=[best[n][0],'best',LB(n)]; shutil.copy(best[n][1],f'best_{n}.txt')
    md.append(f"| {n} | {'**%d**'%T[n][0] if n in exact else '≤ %d'%T[n][0]} | {T[n][0]/n/n:.3f} | {T[n][2]} | {2*n} |")
json.dump(T,open('table.json','w')); print('\n'.join(md))
