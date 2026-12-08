"""What the rows of the orchard do.  (a) gaps even out: CV of the middle-half gaps of row k;
(b) near misses: the closest a root of f_n^(k), k>=2, comes to a prime p_i <= p_n, in units of the
local root spacing of that row;  (c) how much of the triangle the 2-adic lemma certifies."""
import sys, numpy as np
from math import comb
d = np.load(sys.argv[1]); ps, R = d['ps'], d['R']; n = len(ps)
print('n', n, 'p_n', ps[-1], 'mean', ps.mean())
print('row  trees  CV(gaps)   max/min gap')
for k in [0, 1, 2, 3, 5, 8, 12, 20, 40, 80, 120]:
    if k >= n-3: break
    g = np.diff(R[k, :n-k]); print('%3d  %4d   %.3f     %.2f' % (k, n-k, g.std()/g.mean(), g.max()/g.min()))
best = []
for k in range(2, n-1):
    row = R[k, :n-k]; g = np.diff(row)
    for i, p in enumerate(ps):
        j = np.searchsorted(row, p)
        cands = [c for c in (j-1, j) if 0 <= c < len(row)]
        c = min(cands, key=lambda c: abs(row[c]-p)); dist = abs(row[c]-p)
        sp = g[min(max(c-1, 0), len(g)-1)] if len(g) else 1.0
        best.append((dist/sp, dist, k, p))
best.sort()
print('cells', len(best), ' closest approaches (dist/spacing, dist, k, prime):')
for b in best[:6]: print('   %.2e  %.2e  k=%d  p=%d' % b)
rel = np.array([b[0] for b in best])
print('fraction with rel < 1e-2: %.4f  < 1e-3: %.5f   (uniform would give 0.02, 0.002)' % ((rel < 1e-2).mean(), (rel < 1e-3).mean()))
# 2-adic lemma coverage
cov = tot = 0
for i, p in enumerate(ps):
    t = sum(1 for q in ps if q > 2 and (q-p) % 4 != 0)
    for k in range(1, n):
        m = n-k; tot += 1
        cov += (comb(n-1, m) % 2 == 1) if p == 2 else (comb(t, m-1) % 2 == 1)
print('2-adic lemma certifies %d of %d cells (%.1f%%)' % (cov, tot, 100*cov/tot))
