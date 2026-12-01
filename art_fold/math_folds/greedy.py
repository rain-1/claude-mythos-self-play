import numpy as np
from scipy.optimize import minimize
from fastfold import area
import mkspec
o, c, N = mkspec.reps(2)
fan = lambda n: np.sin(np.pi/3/2**n)/np.sin(2*np.pi/3-np.pi/3/2**n)
def ext(p0, k=1, ng=(90, 121)):
    """best single extra fold (global grid + polish), repeated k times"""
    p = list(p0)
    for _ in range(k):
        t2 = np.linspace(0, np.pi, ng[0], endpoint=False); d2 = np.linspace(-0.9, 0.9, ng[1])
        best = sorted((area(p+[a, b]), a, b) for a in t2 for b in d2)
        outs = []
        for v, a, b in best[:8]:
            r = minimize(lambda q: area(p+[q[0], q[1]]), [a, b], method='Nelder-Mead', options=dict(xatol=1e-11, fatol=1e-14, initial_simplex=[[a, b], [a+0.02, b], [a, b+0.01]]))
            outs.append((r.fun, r.x[0], r.x[1]))
        outs.sort(); p += [outs[0][1], outs[0][2]]
    return p, area(p)
for r in o:
    p0 = list(r[1:])
    line = ['%.7f' % r[0]]
    p = p0
    for n in (3, 4, 5, 6):
        p, a = ext(p, 1)
        line.append('n=%d %.7f (fan %.7f, c=%.5f)' % (n, a, fan(n), a*2**n))
    print(' | '.join(line), flush=True)
