# independent checker for a configuration: beams = list of ((ax,ay),(bx,by)); returns (ok, m, message)
import math,sys,json
def check(n,beams,directed=True):
    L={a for a,b in beams}
    if len(L)!=len(beams): return False,'two beams from one lighthouse'
    if {b for a,b in beams}!=L: return False,'beam ends are not exactly the lighthouses'
    seen=set(); lit=set()
    for a,b in beams:
        if a==b: return False,'self'
        dx,dy=b[0]-a[0],b[1]-a[1]; g=math.gcd(abs(dx),abs(dy)); v=(dx//g,dy//g)
        if not directed and (v[0]<0 or (v[0]==0 and v[1]<0)): v=(-v[0],-v[1])
        if v in seen: return False,f'parallel {v}'
        seen.add(v)
        for t in range(1,g+1):
            p=(a[0]+t*(dx//g),a[1]+t*(dy//g))
            if not (0<=p[0]<n and 0<=p[1]<n): return False,'outside'
            if t<g and p in L: return False,f'blocked at {p}'
            lit.add(p)
    if len(lit)!=n*n: return False,f'{n*n-len(lit)} dark islands'
    return True,'ok'
def load(fn,n=None):
    if fn.endswith('.json'):
        d=json.load(open(fn)); return d['n'],[(tuple(a),tuple(b)) for a,b in d['beams']]
    B=[tuple(map(int,l.split())) for l in open(fn) if l.strip()]; return n,[((a,b),(c,d)) for a,b,c,d in B]
if __name__=="__main__":
    for fn in sys.argv[1:]:
        n=None
        if 'log' in fn: continue
        if fn.endswith('.txt'): n=int(__import__('re').findall(r'_(\d+)',fn)[0])
        if 'log' in fn or (fn.endswith('.json') and 'beams' not in json.load(open(fn))): continue
        n,B=load(fn,n); print(fn,n,len(B),check(n,B,'_U' not in fn))
