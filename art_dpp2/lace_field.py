"""escape time / period of the tower c^c^c^... over the complex plane.  usage: lace_field.py Q xa xb ya yb N out.npz"""
import sys, numpy as np, numba as nb, math, cmath
Q = int(sys.argv[1]); xa, xb, ya, yb = map(float, sys.argv[2:6]); N = int(sys.argv[6]); OUT = sys.argv[7]
@nb.njit(parallel=True)
def field(Q, xa, xb, ya, yb, N):
    esc = np.zeros((Q, Q), np.int32); per = np.zeros((Q, Q), np.int32)
    for j in nb.prange(Q):
        y = yb-(j+0.5)/Q*(yb-ya)
        buf = np.zeros(64, np.complex128)
        for i in range(Q):
            x = xa+(i+0.5)/Q*(xb-xa); c = complex(x, y)
            if abs(c) < 1e-12: esc[j, i] = 0; per[j, i] = 1; continue
            L = cmath.log(c); z = c; e = 0
            for n in range(2, N+1):
                w = z*L
                if w.real > 700.0: e = n; break
                z = cmath.exp(w)
            if e > 0: esc[j, i] = e; continue
            # bounded so far: look for a period up to 32
            for n in range(64):
                buf[n] = z; w = z*L
                if w.real > 700.0: e = N+n+1; break
                z = cmath.exp(w)
            if e > 0: esc[j, i] = e; continue
            p = 0
            for q in range(1, 33):
                ok = True
                for n in range(0, 64-q, 7):
                    if abs(buf[n+q]-buf[n]) > 1e-5*(1.0+abs(buf[n])): ok = False; break
                if ok: p = q; break
            per[j, i] = p if p > 0 else 99
    return esc, per
esc, per = field(Q, xa, xb, ya, yb, N)
np.savez_compressed(OUT, esc=esc, per=per); print('saved', OUT, 'bounded', (esc == 0).mean(), 'periods', np.bincount(per[esc == 0].ravel(), minlength=8)[:8])
