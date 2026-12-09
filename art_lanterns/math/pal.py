"""r(n) = number of unordered {p,q}, p<=q palindromes >=0 (0 allowed), p+q=n, for n < 10^K."""
import numpy as np, sys
from numba import njit
def pals(limit):
    out=[0]
    for L in range(1,len(str(limit))+1):
        h=(L+1)//2
        for a in range(10**(h-1),10**h):
            s=str(a); p=int(s+s[::-1][L%2:])
            if p<limit: out.append(p)
    return np.array(sorted(out),dtype=np.int64)
@njit(cache=True)
def count(P,N):
    r=np.zeros(N,dtype=np.uint16)
    m=len(P)
    for i in range(m):
        for j in range(i,m):
            s=P[i]+P[j]
            if s>=N: break
            r[s]+=1
    return r
if __name__=="__main__":
    K=int(sys.argv[1]); N=10**K
    P=pals(N); r=count(P,N)
    np.save(f"r{K}.npy",r)
    for k in range(1,K+1):
        seg=r[10**(k-1):10**k]
        print(k,"digits: sums of two:",int((seg>0).sum()),"of",len(seg),"frac %.5f"%((seg>0).mean()),"max r",int(seg.max()),"pos-only (both>0, or pal itself counts via 0)")
