"""MO 417026: I_n = int_0^inf dx / (x^^n) for even n: increasing?  limit?"""
from mpmath import mp, mpf, quad, exp, log, lambertw, e, inf
mp.dps=30
def tower(x,n):
    y=mpf(1)
    for _ in range(n):
        t=y*log(x)
        if t>2000: return mpf('inf')
        y=exp(t)
    return y
def I(n):
    f=lambda x: 0 if x==0 else 1/tower(x,n)
    pts=[0,mpf('0.001'),mpf('0.01'),exp(-e),mpf('0.1'),mpf('0.3'),mpf('0.6'),1,mpf('1.2'),exp(1/e),mpf('1.5'),mpf('1.7'),2,3,6]
    return quad(f,pts,maxdegree=10)
def limitfun(x):  # limit of even towers
    if x>exp(1/e): return mpf('inf')
    if x>=exp(-e): return exp(-lambertw(-log(x)))
    a=mpf(1)                       # upper branch of the 2-cycle: iterate x^(x^a) from 1
    for _ in range(100000):
        b=x**(x**a)
        if abs(b-a)<mpf(10)**(-25): break
        a=b
    return a
if __name__=="__main__":
    prev=None
    for n in range(2,42,2):
        v=I(n); print(n, mp.nstr(v,15), '' if prev is None else mp.nstr(v-prev,5), flush=True); prev=v
    L=quad(lambda x: 0 if x==0 else 1/limitfun(x), [0,mpf('0.001'),mpf('0.01'),mpf('0.03'),mpf('0.05'),mpf('0.06'),exp(-e),mpf('0.1'),mpf('0.3'),1,mpf('1.3'),mpf('1.42'),exp(1/e)])
    print("limit integral", mp.nstr(L,12))
