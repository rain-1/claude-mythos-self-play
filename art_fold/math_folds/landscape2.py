"""hi-res g(L1) on the fundamental domain theta in [60,90] deg, d in [-0.88,0.88]; rows i0..i1"""
import numpy as np, sys, time
from scipy.optimize import minimize
from fastfold import area
NT, ND = 91, 353
i0, i1 = int(sys.argv[1]), int(sys.argv[2])
ths = np.radians(np.linspace(60, 90, NT)); ds = np.linspace(-0.88, 0.88, ND)
G = np.full((NT, ND), np.nan)
t2 = np.linspace(0, np.pi, 60, endpoint=False); d2 = np.linspace(-0.9, 0.9, 73)
t0 = time.time()
for i in range(i0, i1):
    th = ths[i]
    for j, d in enumerate(ds):
        if area([th, d]) > 5: continue
        best = sorted((area([th, d, a, b]), a, b) for a in t2 for b in d2)
        out = 9
        for v, a, b in best[:4]:
            r = minimize(lambda p: area([th, d, p[0], p[1]]), [a, b], method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-11, initial_simplex=[[a, b], [a+0.03, b], [a, b+0.02]]))
            out = min(out, r.fun)
        G[i, j] = out
    if (i-i0) % 5 == 0: print(i, time.time()-t0, flush=True)
np.save(f'G2_{i0}_{i1}.npy', G[i0:i1])
