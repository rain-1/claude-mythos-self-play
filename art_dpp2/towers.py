"""shared maths: even power towers h_2k(x) and their limit L(x)."""
import numpy as np, math
from scipy.special import lambertw
E = math.e; X0 = math.exp(-E); ETA = math.exp(1/E)
def even_towers(x, ks):
    """dict k -> 1/h_{2k}(x) (0 where the tower has overflowed)"""
    x = np.asarray(x, np.float64); lx = np.log(x); h = x.copy(); out = {}; alive = np.ones(x.shape, bool)
    K = max(ks); ks = set(ks)
    for m in range(2, 2*K+1):
        a = np.where(alive, h*lx, 0.0); alive &= a < 700; h = np.where(alive, np.exp(np.minimum(a, 700)), np.inf)
        if m % 2 == 0 and m//2 in ks: out[m//2] = np.where(alive, 1.0/h, 0.0)
    return out
def all_storeys(x, N):
    """array (N, len(x)) of h_1..h_N (inf after overflow)"""
    x = np.asarray(x, np.float64); lx = np.log(x); h = x.copy(); H = np.empty((N, len(x))); H[0] = h
    for m in range(1, N):
        with np.errstate(over='ignore', invalid='ignore'):
            h = np.exp(np.minimum(h*lx, 800)); h[h > 1e300] = np.inf
        H[m] = h
    return H
def limit_inv(x):
    """1/L(x): L = lim h_2k.  upper 2-cycle branch for x<e^-e, the fixed point up to e^(1/e), 0 beyond."""
    x = np.asarray(x, np.float64); out = np.zeros_like(x); lx = np.log(x)
    mid = (x >= X0) & (x <= ETA)
    with np.errstate(divide='ignore', invalid='ignore'):
        u = np.where(np.abs(lx) < 1e-12, 1.0, np.real(lambertw(-lx))/(-lx))
    out[mid] = 1/u[mid]
    lo = x < X0
    if lo.any():
        xl = x[lo]; l = lx[lo]; ustar = np.real(lambertw(-l))/(-l)
        a = ustar*(1+1e-9)+1e-12; b = np.ones_like(xl)
        for _ in range(80):
            c = (a+b)/2; g = np.exp(l*np.exp(l*c)) - c
            a = np.where(g > 0, c, a); b = np.where(g > 0, b, c)
        out[lo] = 1/((a+b)/2)
    return out
if __name__ == '__main__':
    ks = [2,3,4,6,8,12,16,24,32,48,64,96,128,256,512,1024,4096]
    x = np.array([X0, 0.03, 0.1, 0.2, 0.5, 1.2, 1.44, 1.46, 1.5, 1.6, 1.8])
    T = even_towers(x, ks); print('x     ', x); print('limit ', np.round(limit_inv(x), 4))
    for k in ks: print(k, np.round(T[k], 4))
    xs = np.linspace(1e-4, 0.3, 3000); T = even_towers(xs, ks)
    for k in ks: i = T[k].argmax(); print(k, 'peak', round(T[k][i], 4), 'at', round(xs[i], 4))
