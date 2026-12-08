"""Local obstructions.  V[i,k] = f_n^(k)(p_i)/k! = e_{n-k}(p_i - p_j : j != i)  (exact integers).
For each (i,k), k=1..n-1: the least prime l with l not dividing V  (so V != 0 is certified mod l).
Checks the 2-adic lemma:  for p_i odd, t = #{odd primes p_j<=p_n, p_j != p_i mod 4}:
   v_2(V) = (n-k-1) exactly when C(t, n-k-1) is odd;   for p_i = 2: V odd iff C(n-1, n-k) odd."""
import sys, numpy as np
from flint import fmpz_poly, fmpz
from sympy import primerange, prime
from math import comb
n = int(sys.argv[1])
ps = list(primerange(2, prime(n)+1))
small = list(primerange(2, 400))
L = np.zeros((n, n), int); bad = 0; lem = 0; lemtot = 0
for i, p in enumerate(ps):
    g = fmpz_poly([1])
    for q in ps:
        if q != p: g *= fmpz_poly([p-q, 1])      # prod (x + (p - q)) ; coeff of x^(k-1) = e_{n-k}
    co = g.coeffs()
    t = sum(1 for q in ps if q > 2 and (q-p) % 4 != 0)
    for k in range(1, n+1):
        V = int(co[k-1]); m = n-k
        if V == 0: bad += 1; print('ZERO', n, p, k); continue
        for l in small:
            if V % l: break
        if k < n: L[i, k] = l
        # lemma
        if p > 2 and m >= 1:
            v2 = (V & -V).bit_length()-1
            if comb(t, m-1) % 2 == 1:
                lemtot += 1; lem += (v2 == m-1)
        if p == 2:
            assert (V % 2 == 1) == (comb(n-1, m) % 2 == 1)
print('n', n, 'zeros', bad, 'lemma holds', lem, 'of', lemtot, 'cells', n*(n-1))
u, c = np.unique(L[:, 1:], return_counts=True)
print(dict(zip(u.tolist(), c.tolist())))
np.save(f'least_{n}.npy', L)
