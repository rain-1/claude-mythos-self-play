from lights import *
p=11; N=1023; one=((1<<p)-1)^1
A=0b10111  # {0,1,2,4}
el=[one]; 
for k in range(1,N): el.append(mul(el[-1],A,p))
assert len(set(el))==N and mul(el[-1],A,p)==one
log={e:k for k,e in enumerate(el)}
x=rot(one,1,p); print("log x =",log[x], "log x mod 93,11:",log[x]%93,log[x]%11)
sym=[k for k in range(N) if is_sym(el[k],p)]
print("symmetric:",len(sym), "all k%3==0:",all(k%3==0 for k in sym))
print("mirror k->32k:", all(log[mirror(el[k],p)]==32*k%N for k in range(N)))
print("square k->2k:", all(log[mul(el[k],el[k],p)]==2*k%N for k in range(N)))
from math import gcd
gens=[k for k in range(N) if gcd(k,N)==1]
wt=lambda a: bin(a).count("1")
import collections
print("weights of all:",collections.Counter(wt(e) for e in el))
print("weights of gens:",collections.Counter(wt(el[k]) for k in gens))
print("weights of sym:",collections.Counter(wt(el[k]) for k in sym))
for c in (1,2): print("coset",c,collections.Counter(wt(el[k]) for k in range(N) if k%3==c))
import json; json.dump(dict(el=el,logx=log[x]),open("f1024.json","w"))
