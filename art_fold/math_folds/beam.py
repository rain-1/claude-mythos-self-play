"""n-fold search seeded from good (n-1)-fold configurations: global scan of the last fold, then joint polish."""
import numpy as np, sys, glob, time
from scipy.optimize import minimize
from fastfold import area
n = int(sys.argv[1]); K = int(sys.argv[2]); src = sys.argv[3]
rows = np.vstack([np.load(f) for f in sorted(glob.glob(src))]); rows = rows[rows[:, 0] < 5]; rows = rows[np.argsort(rows[:, 0])]
# thin out near-duplicates by value, keep K seeds spread over the range
keep = []; seen = {}
for r in rows:
    k = round(r[0], 3); seen[k] = seen.get(k, 0)+1
    if seen[k] <= 6: keep.append(r)
seeds = keep[:K]
t2 = np.linspace(0, np.pi, 72, endpoint=False); d2 = np.linspace(-0.8, 0.8, 97)
rng = np.random.default_rng(n); res = []; t0 = time.time()
fan = np.sin(np.pi/3/2**n)/np.sin(2*np.pi/3-np.pi/3/2**n)
for si, r in enumerate(seeds):
    p0 = list(r[1:])
    best = sorted((area(p0+[a, b]), a, b) for a in t2 for b in d2)
    for v, a, b in best[:3]:
        p = np.array(p0+[a, b]); f = v
        for it in range(6):
            simp = p[None, :] + np.vstack([np.zeros(2*n), rng.standard_normal((2*n, 2*n))*10**rng.uniform(-3, -1.5)])
            q = minimize(area, p, method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, maxiter=6000, maxfev=6000, initial_simplex=simp))
            if q.fun < f: f, p = q.fun, q.x
        res.append(np.concatenate([[f], p]))
    if si % 25 == 0: print(si, time.time()-t0, 'best so far %.9f' % min(x[0] for x in res), 'fan %.9f' % fan, flush=True)
res = np.array(res); res = res[np.argsort(res[:, 0])]
np.save(f'beam_{n}.npy', res)
v = np.round(res[:, 0], 5); u, c = np.unique(v, return_counts=True)
print('best %.10f fan %.10f diff %.2e' % (res[0, 0], fan, res[0, 0]-fan)); print(list(zip(u.tolist(), c.tolist()))[:40])
