"""Class transpositions tau_{r1(m1),r2(m2)} and cycles of a product."""
from collections import Counter
def tau(r1,m1,r2,m2):
    def f(n):
        if n%m1==r1: return r2+(n-r1)//m1*m2
        if n%m2==r2: return r1+(n-r2)//m2*m1
        return n
    return f
def cycle(n,f,cap=5000):
    c=[n]; x=f(n)
    while x!=n and len(c)<cap: c.append(x); x=f(x)
    return c
if __name__=="__main__":
    t1=tau(18,28,0,40); t2=tau(5,15,4,42)
    s=lambda n: t2(t1(n))   # apply t1 then t2
    C=Counter(); ex={}
    for n in range(0,200000):
        c=cycle(n,s); C[len(c)]+=1; ex.setdefault(len(c),c)
    print(sorted(C.items()))
    for L in sorted(ex): print(L, ex[L][:60])
