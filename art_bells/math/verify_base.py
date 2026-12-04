"""verify_base.py a b — recompute block b in base a straight from the definition
(all (b+1)^2 entries by pow), then the exact determinant through the stray subgraph (Lemma 1)
and, for a cross-check, the determinant modulo two large primes by Gaussian elimination."""
import sys, json
import numpy as np
from analysis import cycles_det
a, b = int(sys.argv[1]), int(sys.argv[2])
first = np.load("data/first32.npy")
lo, hi = int(first[b]), int(first[b + 1] - 1)
# primes in [lo, hi]
n = hi - lo + 1
s = np.ones(n, bool)
for r in range(2, int(hi ** .5) + 1):
    st = max(r * r, (lo + r - 1) // r * r)
    s[st - lo::r] = False
ps = [int(x) + lo for x in np.nonzero(s)[0]]
assert len(ps) == b + 1, (len(ps), b + 1)
edges = []
for p in ps:
    e = p - 1
    for q in ps:
        if q != p and pow(a, e, q) == 1:
            edges.append((p, q))
det = cycles_det(edges)
mut = sorted({(min(p, q), max(p, q)) for p, q in edges if (q, p) in set(edges)})
print("base %d block %d: %d primes %d..%d, %d strays from the definition, mutual pairs %s, det = %d" % (a, b, len(ps), lo, hi, len(edges), mut, det))
# modular cross-check of the full matrix
ix = {p: i for i, p in enumerate(ps)}
for MOD in (1000003, 998244353):
    M = np.eye(len(ps), dtype=np.int64)
    for p, q in edges: M[ix[p], ix[q]] = 1
    d = 1
    N = len(ps)
    for c in range(N):
        piv = np.nonzero(M[c:, c])[0]
        if piv.size == 0: d = 0; break
        pv = piv[0] + c
        if pv != c:
            M[[c, pv]] = M[[pv, c]]; d = -d
        d = d * int(M[c, c]) % MOD
        inv = pow(int(M[c, c]), MOD - 2, MOD)
        rows = np.nonzero(M[c + 1:, c])[0] + c + 1
        if rows.size:
            f = (M[rows, c] * inv) % MOD
            M[rows] = (M[rows] - f[:, None] * M[c][None, :]) % MOD
    print("  det mod %d = %d" % (MOD, d % MOD))
json.dump(dict(base=a, block=b, primes=len(ps), lo=lo, hi=hi, strays=len(edges), mutual=mut, det=det), open("data/verify_base%d_block%d.json" % (a, b), "w"))
