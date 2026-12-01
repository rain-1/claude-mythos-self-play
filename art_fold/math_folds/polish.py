import numpy as np, sys, glob
from scipy.optimize import minimize
from fastfold import area
n = int(sys.argv[1])
rows = np.vstack([np.load(f) for f in sorted(glob.glob(f'fbest_{n}_*.npy'))])
rows = rows[rows[:, 0] < 5]; rows = rows[np.argsort(rows[:, 0])]
keep = []; seen = {}
for r in rows:
    k = round(r[0], 4); seen[k] = seen.get(k, 0)+1
    if seen[k] <= 3: keep.append(r)
rows = np.array(keep)[:int(sys.argv[2])]
print('polishing', len(rows), flush=True)
out = []
rng = np.random.default_rng(0)
for r in rows:
    p = r[1:].copy(); f = r[0]
    for it in range(60):
        sc = 10**rng.uniform(-4, -1.3)
        simp = p[None, :] + np.vstack([np.zeros(2*n), rng.standard_normal((2*n, 2*n))*sc])
        q = minimize(area, p, method='Nelder-Mead', options=dict(xatol=1e-12, fatol=1e-15, maxiter=4000, maxfev=4000, initial_simplex=simp))
        if q.fun < f - 1e-13: 
            stall = 0; f = q.fun; p = q.x
        else:
            stall = stall+1 if it else 1
            if stall >= 8: break
    out.append(np.concatenate([[f], p]))
out = np.array(out); out = out[np.argsort(out[:, 0])]
np.save(f'polished_{n}.npy', out)
v = np.round(out[:, 0], 6); u, c = np.unique(v, return_counts=True)
print(n, len(out)); print([(a, b) for a, b in zip(u.tolist(), c.tolist())][:80])
