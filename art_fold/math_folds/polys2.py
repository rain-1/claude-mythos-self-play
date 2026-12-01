"""the same game on other paper (area 1): random search AND beam (extend the best (n-1)-fold
configurations by a global scan of the next fold, then polish all creases together)."""
import numpy as np, sys, time
from scipy.optimize import minimize
from fastfold import fold_area
def reg(k):
    a = np.pi/2 + 2*np.pi*np.arange(k)/k; P = np.stack([np.cos(a), np.sin(a)], 1)
    return P/np.sqrt(0.5*k*np.sin(2*np.pi/k))
def triangle(A, B):
    A, B = np.radians(A), np.radians(B); C = np.pi-A-B
    c = 1.0; b = np.sin(B)/np.sin(C)
    P = np.array([[0, 0], [c, 0], [b*np.cos(A), b*np.sin(A)]])
    ar = 0.5*c*b*np.sin(A); P = P/np.sqrt(ar); return P - P.mean(0)
shapes = {'square': reg(4), 'pentagon': reg(5), 'hexagon': reg(6), 'heptagon': reg(7), 'octagon': reg(8), 'tri 45-45-90': triangle(45, 45), 'tri 30-60-90': triangle(30, 60),
          'tri 36-72-72': triangle(72, 72), 'tri 20-80-80': triangle(80, 80), 'tri 30-30-120': triangle(30, 30), 'tri 40-60-80': triangle(40, 60)}
sel = sys.argv[1:] or list(shapes)
rng = np.random.default_rng(0)
def polish(f, p, n, reps=5):
    best = f(p)
    for it in range(reps):
        simp = p[None, :] + np.vstack([np.zeros(2*n), rng.standard_normal((2*n, 2*n))*10**rng.uniform(-3.5, -1.5)])
        q = minimize(f, p, method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, maxiter=5000, maxfev=5000, initial_simplex=simp))
        if q.fun < best: best, p = q.fun, q.x
    return best, p
for name in sel:
    P = shapes[name]; m = len(P); R = np.abs(P).max()
    f = lambda p: fold_area(np.asarray(p, float), P, m)
    t2 = np.linspace(0, np.pi, 72, endpoint=False); d2 = np.linspace(-R, R, 97)
    pool = [np.zeros(0)]; line = [name]
    for n in (1, 2, 3, 4):
        cand = []
        # beam
        for p0 in pool:
            sc = sorted((f(np.concatenate([p0, [a, b]])), a, b) for a in t2 for b in d2)
            for v, a, b in sc[:4]:
                if v < 5: cand.append(polish(f, np.concatenate([p0, [a, b]]), n))
        # random
        if n <= 3:
            c = []
            for _ in range({1: 5000, 2: 60000, 3: 200000}[n]):
                p = np.ravel([(rng.uniform(0, 2*np.pi), rng.uniform(-0.6, 0.6)*R*0.75**k) for k in range(n)]); v = f(p)
                if v < 5: c.append((v, p))
            c.sort(key=lambda t: t[0])
            for v, p in c[:60]: cand.append(polish(f, p, n, 3))
        cand.sort(key=lambda t: t[0])
        # next pool: distinct by value, up to 40
        pool = []; vals = []
        for v, p in cand:
            if sum(abs(v-w) < 2e-4 for w in vals) < 2: pool.append(p); vals.append(v)
            if len(pool) >= 40: break
        line.append('A%d<=%.7f (x2^n %.5f)' % (n, cand[0][0], cand[0][0]*2**n))
    print(' | '.join(line), flush=True)
