"""the same game on other paper: regular k-gons and a few triangles (area 1). random search + polish."""
import numpy as np, sys, time
from scipy.optimize import minimize
from fastfold import fold_area
def reg(k):
    a = np.pi/2 + 2*np.pi*np.arange(k)/k; P = np.stack([np.cos(a), np.sin(a)], 1)
    return P/np.sqrt(0.5*k*np.sin(2*np.pi/k))
def triangle(A, B):   # angles in degrees at vertices 0,1 ; area 1, centred
    A, B = np.radians(A), np.radians(B); C = np.pi-A-B
    c = 1.0; b = np.sin(B)/np.sin(C)
    P = np.array([[0, 0], [c, 0], [b*np.cos(A), b*np.sin(A)]])
    ar = 0.5*c*b*np.sin(A); P = P/np.sqrt(ar); return P - P.mean(0)
shapes = {'square': reg(4), 'pentagon': reg(5), 'hexagon': reg(6), 'tri 45-45-90': triangle(45, 45), 'tri 30-60-90': triangle(30, 60),
          'tri 36-72-72': triangle(72, 72), 'tri 20-80-80': triangle(80, 80), 'tri 30-30-120': triangle(30, 30), 'tri 40-60-80': triangle(40, 60)}
rng = np.random.default_rng(0)
for name, P in shapes.items():
    m = len(P); R = np.abs(P).max()
    f = lambda p: fold_area(np.asarray(p, float), P, m)
    line = [name]
    for n in (1, 2, 3):
        N = {1: 20000, 2: 150000, 3: 600000}[n]; K = {1: 30, 2: 120, 3: 250}[n]
        c = []
        for _ in range(N):
            p = np.ravel([(rng.uniform(0, 2*np.pi), rng.uniform(-0.6, 0.6)*R*0.75**k) for k in range(n)])
            v = f(p)
            if v < 5: c.append((v, p))
        c.sort(key=lambda t: t[0]); best = 9
        for v, p in c[:K]:
            for rep in range(3):
                simp = p[None, :] + np.vstack([np.zeros(2*n), np.eye(2*n)*0.03/(rep+1)])
                q = minimize(f, p, method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, maxiter=8000, maxfev=8000, initial_simplex=simp)); p = q.x
            best = min(best, q.fun)
        line.append('A%d=%.7f (x2^n %.5f)' % (n, best, best*2**n))
    print(' | '.join(line), flush=True)
