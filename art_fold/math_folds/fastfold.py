"""numba version: paper = list of convex pieces; union area by pruned inclusion-exclusion."""
import numpy as np
from numba import njit
MV = 24
@njit(cache=True)
def parea(P, m):
    s = 0.0
    for i in range(m):
        j = i+1 if i+1 < m else 0
        s += P[i, 0]*P[j, 1] - P[j, 0]*P[i, 1]
    return 0.5*s
@njit(cache=True)
def clip_half(P, m, nx, ny, d, out):
    """part of convex polygon (ccw) with n.x <= d ; returns vertex count"""
    k = 0
    for i in range(m):
        j = i+1 if i+1 < m else 0
        va = P[i, 0]*nx + P[i, 1]*ny - d; vb = P[j, 0]*nx + P[j, 1]*ny - d
        if va <= 0.0:
            out[k, 0] = P[i, 0]; out[k, 1] = P[i, 1]; k += 1
        if (va < 0.0 and vb > 0.0) or (va > 0.0 and vb < 0.0):
            t = va/(va-vb)
            out[k, 0] = P[i, 0] + t*(P[j, 0]-P[i, 0]); out[k, 1] = P[i, 1] + t*(P[j, 1]-P[i, 1]); k += 1
    return k
@njit(cache=True)
def inter(P, m, Q, mq, out, tmp):
    """convex P (ccw) ∩ convex Q (ccw)"""
    k = m
    for i in range(m):
        out[i, 0] = P[i, 0]; out[i, 1] = P[i, 1]
    for e in range(mq):
        f = e+1 if e+1 < mq else 0
        ex = Q[f, 0]-Q[e, 0]; ey = Q[f, 1]-Q[e, 1]
        nx = ey; ny = -ex; d = nx*Q[e, 0] + ny*Q[e, 1]     # outward normal of ccw polygon
        k2 = clip_half(out, k, nx, ny, d, tmp)
        if k2 < 3: return 0
        for i in range(k2):
            out[i, 0] = tmp[i, 0]; out[i, 1] = tmp[i, 1]
        k = k2
    return k
@njit(cache=True)
def contained(P, m, Q, mq):
    # all vertices of P inside convex ccw Q (with tolerance)
    for i in range(m):
        for e in range(mq):
            f = e+1 if e+1 < mq else 0
            cr = (Q[f, 0]-Q[e, 0])*(P[i, 1]-Q[e, 1]) - (Q[f, 1]-Q[e, 1])*(P[i, 0]-Q[e, 0])
            if cr < -1e-13: return False
    return True
@njit(cache=True)
def prune(PP, M, np_):
    keep = np.ones(np_, np.bool_)
    for i in range(np_):
        for j in range(np_):
            if i != j and keep[j] and keep[i]:
                if contained(PP[i], M[i], PP[j], M[j]):
                    # tie-break identical pieces
                    if contained(PP[j], M[j], PP[i], M[i]) and j > i: continue
                    keep[i] = False
    k = 0
    for i in range(np_):
        if keep[i]:
            if k != i:
                M[k] = M[i]
                for v in range(M[i]):
                    PP[k, v, 0] = PP[i, v, 0]; PP[k, v, 1] = PP[i, v, 1]
            k += 1
    return k
@njit(cache=True)
def union_area(PP, M, np_):
    np_ = prune(PP, M, np_)
    # inclusion-exclusion by DFS over subsets with nonempty intersection
    total = 0.0
    stackP = np.zeros((np_+1, MV, 2)); stackM = np.zeros(np_+1, np.int64); idx = np.zeros(np_+1, np.int64)
    tmp = np.zeros((MV, 2))
    for i in range(np_):
        total += parea(PP[i], M[i])
        # start DFS at {i}
        depth = 0
        for v in range(M[i]):
            stackP[0, v, 0] = PP[i, v, 0]; stackP[0, v, 1] = PP[i, v, 1]
        stackM[0] = M[i]; idx[0] = i+1
        while depth >= 0:
            j = idx[depth]
            if j >= np_:
                depth -= 1; continue
            idx[depth] = j+1
            k = inter(stackP[depth], stackM[depth], PP[j], M[j], stackP[depth+1], tmp)
            if k >= 3:
                a = parea(stackP[depth+1], k)
                if a > 1e-15:
                    sign = -1.0 if depth % 2 == 0 else 1.0
                    total += sign*a
                    stackM[depth+1] = k; idx[depth+1] = j+1; depth += 1
    return total
@njit(cache=True)
def fold_area(params, P0, m0):
    nf = len(params)//2; maxp = 1 << nf
    PP = np.zeros((maxp, MV, 2)); M = np.zeros(maxp, np.int64)
    QQ = np.zeros((maxp, MV, 2)); MQ = np.zeros(maxp, np.int64)
    for v in range(m0):
        PP[0, v, 0] = P0[v, 0]; PP[0, v, 1] = P0[v, 1]
    M[0] = m0; cnt = 1
    for f in range(nf):
        th = params[2*f]; d = params[2*f+1]; nx = np.cos(th); ny = np.sin(th)
        c2 = 0; stay = 0.0; moved = 0.0
        for i in range(cnt):
            k = clip_half(PP[i], M[i], nx, ny, d, QQ[c2])
            if k >= 3:
                a = parea(QQ[c2], k)
                if a > 1e-15:
                    MQ[c2] = k; c2 += 1; stay += a
            k = clip_half(PP[i], M[i], -nx, -ny, -d, QQ[c2])
            if k >= 3:
                a = parea(QQ[c2], k)
                if a > 1e-15:
                    # reflect and reverse orientation
                    for v in range(k):
                        s = QQ[c2, v, 0]*nx + QQ[c2, v, 1]*ny - d
                        QQ[c2, v, 0] -= 2*s*nx; QQ[c2, v, 1] -= 2*s*ny
                    for v in range(k//2):
                        for c in range(2):
                            t = QQ[c2, v, c]; QQ[c2, v, c] = QQ[c2, k-1-v, c]; QQ[c2, k-1-v, c] = t
                    MQ[c2] = k; c2 += 1; moved += a
        if stay < 1e-9 or moved < 1e-9: return 9.0
        for i in range(c2):
            M[i] = MQ[i]
            for v in range(MQ[i]):
                PP[i, v, 0] = QQ[i, v, 0]; PP[i, v, 1] = QQ[i, v, 1]
        cnt = c2
    return union_area(PP, M, cnt)
def tri():
    s = np.sqrt(4/np.sqrt(3)); h = s*np.sqrt(3)/2
    return np.array([(-s/2, -h/3), (s/2, -h/3), (0, 2*h/3)])
T0 = tri()
def area(params): return fold_area(np.asarray(params, np.float64), T0, 3)
if __name__ == '__main__':
    import time, folds
    rng = np.random.default_rng(1)
    for n in (1, 2, 3, 4):
        mx = 0; t_f = 0; t_s = 0
        for it in range(200):
            p = np.ravel([(rng.uniform(0, 2*np.pi), rng.uniform(-0.25, 0.25)) for _ in range(n)])
            t0 = time.time(); a = area(p); t_f += time.time()-t0
            t0 = time.time(); b = folds.area(p); t_s += time.time()-t0
            mx = max(mx, abs(a-b))
        print(n, 'max diff', mx, 'us fast', t_f/200*1e6, 'us shapely', t_s/200*1e6)
