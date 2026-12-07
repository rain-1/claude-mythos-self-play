"""Which prime-power classes do the four-light patterns fall into?  (why p = 13 has so few generators)"""
from lights import *
from math import gcd
import itertools
for p,qs in ((11,(3,11,31)),(13,(3,5,7,13)),(19,(3,7,19,73))):
    N=2**(p-1)-1; one=((1<<p)-1)^1
    g=None
    for c in itertools.combinations(range(1,p),3):
        a=1|sum(1<<i for i in c)
        if all(power(a,N//q,p,one)!=one for q in factorint(N)): g=a;break
    log={}; e=one
    for k in range(N): log[e]=k; e=mul(e,g,p)
    pats=[sum(1<<i for i in c) for c in itertools.combinations(range(p),4)]
    print("p",p,"N",N,dict(factorint(N)))
    for q in qs:
        cnt=sum(1 for a in pats if log[a]%q==0)
        print("   four-light patterns that are",q,"-th powers:",cnt,"of",len(pats),"=",round(cnt/len(pats),4),"(random:",round(1/q,4),")")
    for w in range(2,p,2):
        pw=[sum(1<<i for i in c) for c in itertools.combinations(range(p),w)]
        print("   weight",w,": generators",sum(1 for a in pw if gcd(log[a],N)==1),"of",len(pw))
