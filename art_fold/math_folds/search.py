import sys, numpy as np, time
from scipy.optimize import minimize
from folds import *
n = int(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
t0 = time.time()
def rand():
    pieces = [tri()]; p = []
    for k in range(n):
        while True:
            allp = np.vstack(pieces); lo = allp.min(0); hi = allp.max(0)
            th = rng.uniform(0, 2*np.pi); pt = rng.uniform(lo, hi)
            d = pt @ np.array([np.cos(th), np.sin(th)])
            new, stay, moved = fold_pieces(pieces, th, d)
            if stay > 1e-6 and moved > 1e-6: break
        pieces = new; p += [th, d]
    return np.array(p), union_area(pieces).area
cands = sorted([rand() for _ in range(N)], key=lambda x: x[1])
print('sampled', time.time()-t0, [round(c[1], 4) for c in cands[:5]], flush=True)
res = []
for p, a in cands[:int(sys.argv[4])]:
    r = minimize(area, p, method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-12, maxiter=3000, maxfev=3000))
    r = minimize(area, r.x, method='Powell', options=dict(xtol=1e-10, ftol=1e-13, maxfev=3000))
    res.append((r.fun, list(r.x)))
res.sort()
print(n, 'best', res[0][0], 'time', time.time()-t0)
for f, x in res[:10]: print('%.10f' % f, np.round(x, 6), 'grid %.5f' % grid_area(x))
np.save(f'best_{n}_{seed}.npy', np.array([[f]+x for f, x in res[:60]]))
