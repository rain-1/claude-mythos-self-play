"""MO 212361: few distinct interior intersection points of the diagonals of a convex n-gon.
Search family: n-subsets of the vertices of a regular N-gon.
usage: subsets.py N nmin nmax out.json   (exhaustive when small, else annealing)"""
import sys, json, math, numpy as np
from numba import njit
from math import comb

def table(N):
    ang = 2*np.pi*np.arange(N)/N
    P = np.stack([np.cos(ang), np.sin(ang)], 1)
    T = np.full((N, N, N, N), -1, np.int32)
    keys = {}
    for a in range(N):
        for b in range(a+1, N):
            for c in range(b+1, N):
                for d in range(c+1, N):
                    p, r = P[a], P[c]-P[a]
                    q, s = P[b], P[d]-P[b]
                    t = ((q[0]-p[0])*s[1]-(q[1]-p[1])*s[0])/(r[0]*s[1]-r[1]*s[0])
                    x = p+t*r
                    k = (round(x[0]*1e8), round(x[1]*1e8))
                    # tolerate rounding at cell borders
                    hit = None
                    for dx in (0, -1, 1):
                        for dy in (0, -1, 1):
                            if (k[0]+dx, k[1]+dy) in keys: hit = keys[(k[0]+dx, k[1]+dy)]
                    if hit is None:
                        hit = len(keys); keys[k] = hit
                    T[a, b, c, d] = hit
    return T, len(keys)

@njit(cache=True)
def count(S, n, T, stamp, tick):
    c = 0
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                for l in range(k+1, n):
                    t = T[S[i], S[j], S[k], S[l]]
                    if stamp[t] != tick:
                        stamp[t] = tick; c += 1
    return c

@njit(cache=True)
def exhaustive(N, n, T, npts):
    stamp = np.zeros(npts, np.int64); tick = 0
    S = np.arange(n); best = 1 << 60; bestS = S.copy(); nb = 0
    # S[0] = 0 fixed (rotation)
    while True:
        tick += 1
        c = count(S, n, T, stamp, tick)
        if c < best:
            best = c; bestS = S.copy()
        # next combination of S[1:] from 1..N-1
        i = n-1
        while i >= 1 and S[i] == N-n+i: i -= 1
        if i < 1: break
        S[i] += 1
        for j in range(i+1, n): S[j] = S[j-1]+1
    return best, bestS

@njit(cache=True)
def anneal(N, n, T, npts, iters, seed, T0):
    np.random.seed(seed)
    stamp = np.zeros(npts, np.int64); tick = 0
    perm = np.random.permutation(N)
    inS = np.zeros(N, np.bool_)
    for i in range(n): inS[perm[i]] = True
    S = np.where(inS)[0]
    tick += 1; cur = count(S, n, T, stamp, tick)
    best = cur; bestS = S.copy()
    for it in range(iters):
        temp = T0*(1-it/iters)+1e-3
        i = np.random.randint(n); v = np.random.randint(N)
        if inS[v]: continue
        old = S[i]
        inS[old] = False; inS[v] = True
        S2 = np.where(inS)[0]
        tick += 1; c = count(S2, n, T, stamp, tick)
        if c <= cur or np.random.random() < math.exp((cur-c)/temp):
            cur = c; S = S2
            if c < best: best = c; bestS = S2.copy()
        else:
            inS[old] = True; inS[v] = False
    return best, bestS

if __name__ == '__main__':
    N, n0, n1, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    T, npts = table(N)
    res = {}
    for n in range(n0, min(n1, N)+1):
        if comb(N-1, n-1)*comb(n, 4) < 3e10:
            b, S = exhaustive(N, n, T, npts); how = 'exhaustive'
        else:
            b = 1 << 60
            for seed in range(12):
                bb, SS = anneal(N, n, T, npts, 400000, seed, 0.02*comb(n, 4))
                if bb < b: b, S = bb, SS
            how = 'anneal'
        res[n] = dict(N=N, n=n, count=int(b), S=[int(s) for s in S], how=how, generic=comb(n, 4))
        print(N, n, b, comb(n, 4), list(S), how, flush=True)
        json.dump(res, open(out, 'w'))
