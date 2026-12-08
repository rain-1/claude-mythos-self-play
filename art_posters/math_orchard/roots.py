"""MO 518495: f_n(x) = prod_{j<=n}(x - p_j).  Real roots of every derivative f_n^(k), k=0..n-1.
usage: roots.py n out.npz     (rows padded with nan; row k has n-k roots)"""
import sys, time, numpy as np
from flint import fmpz_poly, ctx
from sympy import primerange, prime

def all_roots(n, prec=None):
    ps = list(primerange(2, prime(n)+1))
    f = fmpz_poly([1])
    for p in ps: f *= fmpz_poly([-p, 1])
    R = np.full((n, n), np.nan)
    for k in range(n):
        rs = f.complex_roots()
        xs = sorted(float(r.real.mid()) for r, m in rs)
        assert len(xs) == n-k and all(abs(float(r.imag.mid())) < 1e-9 for r, m in rs)
        R[k, :n-k] = xs
        f = f.derivative()
        # strip content to keep coefficients small
        c = f.content() if f.degree() >= 0 else 1
        if c > 1: f = f // c   # fmpz_poly // int works via scalar
    return np.array(ps), R

if __name__ == '__main__':
    n = int(sys.argv[1]); t = time.time()
    ps, R = all_roots(n)
    np.savez(sys.argv[2], ps=ps, R=R)
    print(n, time.time()-t, R[-1, 0], ps.mean())
