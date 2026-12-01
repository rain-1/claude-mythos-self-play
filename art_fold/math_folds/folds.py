"""Simple folds of a polygon through all layers; silhouette area.
The paper is kept as a list of CONVEX pieces (images of pieces of the original polygon), so every
clip is an exact Sutherland-Hodgman cut of a convex polygon; only the final area uses a union.
fold: reflect the part with n.x > d across the line n.x = d, n = (cos th, sin th)."""
import numpy as np, shapely
from shapely.geometry import Polygon
from shapely.ops import unary_union
def tri():
    s = np.sqrt(4/np.sqrt(3)); h = s*np.sqrt(3)/2
    return np.array([(-s/2, -h/3), (s/2, -h/3), (0, 2*h/3)])
def parea(P):
    x, y = P[:, 0], P[:, 1]
    return 0.5*abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
def clip(P, n, d, keep_le=True):
    """part of convex polygon P with n.x <= d (or >= d)"""
    v = P @ n - d
    if not keep_le: v = -v
    out = []
    m = len(P)
    for i in range(m):
        a, b = P[i], P[(i+1) % m]; va, vb = v[i], v[(i+1) % m]
        if va <= 0: out.append(a)
        if (va < 0 and vb > 0) or (va > 0 and vb < 0):
            t = va/(va-vb); out.append(a + t*(b-a))
    return np.array(out) if len(out) >= 3 else None
def fold_pieces(pieces, th, d):
    n = np.array([np.cos(th), np.sin(th)])
    new = []; moved = 0.0; stay = 0.0
    for P in pieces:
        A = clip(P, n, d, True)
        if A is not None and parea(A) > 1e-15: new.append(A); stay += parea(A)
        B = clip(P, n, d, False)
        if B is not None and parea(B) > 1e-15:
            B = B - 2*np.outer(B @ n - d, n); new.append(B[::-1]); moved += parea(B)
    return new, stay, moved
def union_area(pieces):
    polys = [shapely.set_precision(Polygon(P), 1e-11) for P in pieces]
    polys = [p for p in polys if p.is_valid and p.area > 0]
    return unary_union(polys)
def area(params, P0=None):
    pieces = [tri() if P0 is None else P0]
    for i in range(0, len(params), 2):
        pieces, stay, moved = fold_pieces(pieces, params[i], params[i+1])
        if stay < 1e-9 or moved < 1e-9: return 9.0
    return union_area(pieces).area
def run(params, P0=None):
    pieces = [tri() if P0 is None else P0]; out = [pieces]
    for i in range(0, len(params), 2):
        pieces, _, _ = fold_pieces(pieces, params[i], params[i+1]); out.append(pieces)
    return out
def grid_area(params, N=1500, P0=None):
    """independent check: point membership by unfolding, on an N x N grid"""
    T = tri() if P0 is None else P0
    R = 1.2*np.abs(T).max()
    xs = (np.arange(N)+0.5)/N*2*R - R
    X, Y = np.meshgrid(xs, xs); pts = np.stack([X.ravel(), Y.ravel()], 1)
    k = len(params)//2
    def inside(pts, lvl):
        if lvl == 0:
            ok = np.ones(len(pts), bool)
            for i in range(len(T)):
                a, b = T[i], T[(i+1) % len(T)]
                ok &= ((b[0]-a[0])*(pts[:, 1]-a[1]) - (b[1]-a[1])*(pts[:, 0]-a[0])) >= 0
            return ok
        th, d = params[2*lvl-2], params[2*lvl-1]
        n = np.array([np.cos(th), np.sin(th)])
        v = pts @ n - d
        res = np.zeros(len(pts), bool); idx = np.where(v <= 0)[0]
        if len(idx):
            q = pts[idx]
            r = inside(q, lvl-1)
            r |= inside(q - 2*np.outer(v[idx], n), lvl-1)
            res[idx] = r
        return res
    return inside(pts, k).mean()*(2*R)**2
if __name__ == '__main__':
    print(area([0, 0]), grid_area([0, 0]))
    p = [np.pi/3, 0, np.pi, 0.1509]
    print(area(p), grid_area(p), 'expect 0.30')
    # the question's construction: axis, then bisector of the 30 degree angle
    s = np.sqrt(4/np.sqrt(3)); h = s*np.sqrt(3)/2
    # first fold x<=0 kept (n=(1,0), d=0): triangle (-s/2,-h/3),(0,-h/3),(0,2h/3); 30 deg at top
    th = np.pi/2 + np.radians(15) ; 
    for sgn in (1, -1):
        th2 = np.radians(90+15*sgn) ; n = np.array([np.cos(th2), np.sin(th2)]); d = n @ np.array([0, 2*h/3])
        print(area([0, 0, th2, d]), area([0, 0, th2+np.pi, -d]), 2-np.sqrt(3))
