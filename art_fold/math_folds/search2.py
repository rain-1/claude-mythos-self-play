import sys, numpy as np, time
from scipy.optimize import minimize
from fastfold import area, T0, fold_area
import folds
n = int(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3]); K = int(sys.argv[4])
rng = np.random.default_rng(seed); t0 = time.time()
def rand():
    while True:
        p = []
        for k in range(n):
            th = rng.uniform(0, 2*np.pi); d = rng.uniform(-0.45, 0.45)*0.75**k
            p += [th, d]
        a = area(p)
        if a < 5: return np.array(p), a
cands = sorted([rand() for _ in range(N)], key=lambda x: x[1])
print('sampled', time.time()-t0, [round(c[1], 4) for c in cands[:5]], flush=True)
res = []
for p, a in cands[:K]:
    for rep in range(3):
        r = minimize(area, p, method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, maxiter=20000, maxfev=20000, initial_simplex=p[None, :] + np.vstack([np.zeros(2*n), np.eye(2*n)*0.03/(rep+1)])))
        p = r.x
    res.append((r.fun, list(r.x)))
res.sort()
print(n, 'best', res[0][0], 'time', time.time()-t0)
v = np.round([r[0] for r in res], 5); u, c = np.unique(v, return_counts=True); print('distinct', list(zip(u.tolist(), c.tolist()))[:30])
for f, x in res[:6]: print('%.10f' % f, np.round(x, 6), 'shapely %.8f' % folds.area(x), 'grid %.5f' % folds.grid_area(x))
np.save(f'fbest_{n}_{seed}.npy', np.array([[f]+x for f, x in res]))
