"""g(L1) = min over the second fold of the silhouette area, for every first fold L1 = (theta, d).
By the symmetry of the triangle it is enough to take theta in [30,90] deg (normal direction), all d."""
import numpy as np, sys, time
from scipy.optimize import minimize
from fastfold import area, T0
NT, ND = int(sys.argv[1]), int(sys.argv[2])
ths = np.radians(np.linspace(30, 90, NT)); ds = np.linspace(-0.88, 0.88, ND)
G = np.full((NT, ND), np.nan); F1 = np.full((NT, ND), np.nan); ARG = np.zeros((NT, ND, 2))
t2 = np.linspace(0, np.pi, 60, endpoint=False); d2 = np.linspace(-0.9, 0.9, 73)
t0 = time.time()
for i, th in enumerate(ths):
    for j, d in enumerate(ds):
        f1 = area([th, d])
        if f1 > 5: continue
        F1[i, j] = f1
        best = []
        for a in t2:
            for b in d2:
                v = area([th, d, a, b])
                if v < 5: best.append((v, a, b))
        best.sort()
        out = (9, 0, 0)
        for v, a, b in best[:4]:
            r = minimize(lambda p: area([th, d, p[0], p[1]]), [a, b], method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-12, initial_simplex=[[a, b], [a+0.03, b], [a, b+0.02]]))
            if r.fun < out[0]: out = (r.fun, r.x[0], r.x[1])
        G[i, j] = out[0]; ARG[i, j] = out[1:]
    if i % 5 == 0: print(i, time.time()-t0, np.nanmin(G[i]), flush=True)
np.savez(f'landscape_{NT}_{ND}.npz', G=G, F1=F1, ARG=ARG, ths=ths, ds=ds)
print('min', np.nanmin(G), 2-np.sqrt(3))
