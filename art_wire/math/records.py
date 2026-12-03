# record times of the greedy sequence, n<=512, using exact m(n) (OEIS A003002, n<=43) and verified upper bounds
import json
r3={}
for l in open('b003002.txt'):
    if l.strip():
        a,b=map(int,l.split()); r3[a]=b
m={}
for N in sorted(r3):
    if r3[N] not in m: m[r3[N]]=N
db={int(k):v[0] for k,v in json.load(open('verified_db.json')).items()}
def stan(K):
    out=[];x=0
    while len(out)<K:
        t=x;ok=True
        while t:
            if t%3==2: ok=False;break
            t//=3
        if ok: out.append(x+1)
        x+=1
    return out
if __name__=='__main__':
    a=stan(600)
    ub={}
    for n in range(1,513):
        c=[db[k] for k in db if k>=n]
        ub[n]=min(c) if c else None
    rec=[n for n in range(1,44) if a[n-1]==m[n]]
    print('records n<=43:',rec)
    und=[(n,a[n-1],ub[n]) for n in range(44,513) if not (ub[n] and ub[n]<a[n-1])]
    print('n in 44..512 where verified sets do not beat greedy:',und)
