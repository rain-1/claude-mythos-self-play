# counting lower bound: each beam of primitive direction (a,b), r=max(|a|,|b|), lights <= floor((n-1)/r) islands,
# and each direction may be used once.  directed: 8*phi(r) directions of sup-norm r; undirected: 4*phi(r).
import sys, math
from sympy import totient
def LB(n, directed=True):
    need=n*n; m=0
    for r in range(1,n):
        k=(n-1)//r; c=(8 if directed else 4)*int(totient(r))
        if k*c>=need: return m+ -(-need//k)
        need-=k*c; m+=c
    return None
if __name__=="__main__":
    for n in list(range(2,41))+[50,100,200,400,1000,4000]:
        a,b=LB(n),LB(n,False)
        print(n,a,b, round(a/n/n,4), (round(b/n/n,4) if b else None))
    print('pi^2/96',math.pi**2/96,'pi^2/48',math.pi**2/48)
