"""fine scan of g(L1) = min_L2 area near the symmetry axis (normal 60 deg, d = 0)."""
import numpy as np, time
from scipy.optimize import minimize
from fastfold import area
N = 81
dth = np.radians(np.linspace(-4, 4, N)); dd = np.linspace(-0.06, 0.06, N)
t2 = np.linspace(0, np.pi, 45, endpoint=False); d2 = np.linspace(-0.9, 0.9, 61)
G = np.zeros((N, N)); t0 = time.time()
for i, a_ in enumerate(dth):
    for j, b_ in enumerate(dd):
        th, d = np.pi/3 + a_, b_
        best = sorted((area([th, d, a, b]), a, b) for a in t2 for b in d2)
        out = 9
        for v, a, b in best[:4]:
            r = minimize(lambda p: area([th, d, p[0], p[1]]), [a, b], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13, initial_simplex=[[a, b], [a+0.03, b], [a, b+0.02]]))
            out = min(out, r.fun)
        G[i, j] = out
    if i % 10 == 0: print(i, time.time()-t0, flush=True)
np.savez('nearaxis.npz', G=G, dth=dth, dd=dd)
c = N//2; A2 = 2-np.sqrt(3)
print('centre', G[c, c]-A2)
print('along theta (d=0):', np.round((G[:, c]-A2)[c-5:c+6], 5), 'slope per rad', (G[c+1, c]-A2)/(dth[c+1]), (G[c-1, c]-A2)/(-dth[c-1]))
print('along d (theta=0):', np.round((G[c, :]-A2)[c-5:c+6], 5), 'slope', (G[c, c+1]-A2)/dd[c+1], (G[c, c-1]-A2)/(-dd[c-1]))
R = np.hypot(dth[:, None]*0.5, dd[None, :]); m = R > 0
print('min of (g-A2)/dist', np.min((G-A2)[m]/R[m]), 'min g-A2 off centre', np.min((G-A2)[m]))
