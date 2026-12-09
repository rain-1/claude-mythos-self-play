"""Tables for the 27-point covering-trail search (MO 499505).
Lines = all 253 lines through >= 2 points of {0,1,2}^3.  S[i][j] = parameter on line i of its
unique intersection with line j (nan if none)."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
import pickle

P = list(product(range(3), repeat=3))
idx = {p: i for i, p in enumerate(P)}

def prim(d):
    g = gcd(gcd(abs(d[0]), abs(d[1])), abs(d[2]))
    d = tuple(x // g for x in d)
    for x in d:
        if x:
            return d if x > 0 else tuple(-y for y in d)

lines = {}
for p, q in combinations(P, 2):
    d = prim(tuple(b - a for a, b in zip(p, q)))
    # canonical base point: the grid point on the line with smallest parameter
    pts = [r for r in P if r == p or prim(tuple(b - a for a, b in zip(p, r))) == d]
    pts.sort(key=lambda r: sum(a * b for a, b in zip(r, d)))
    lines[(pts[0], d)] = pts
L = sorted(lines)
assert len(L) == 253, len(L)

def param(p0, d, r):
    for a, b, c in zip(p0, d, r):
        if b:
            return F(c - a, b)

def inter(i, j):
    (p, d), (q, e) = L[i], L[j]
    # solve p + s d = q + u e
    cr = (d[1]*e[2]-d[2]*e[1], d[2]*e[0]-d[0]*e[2], d[0]*e[1]-d[1]*e[0])
    if cr == (0, 0, 0):
        return None
    w = tuple(b - a for a, b in zip(p, q))
    if sum(a * b for a, b in zip(w, cr)) != 0:
        return None
    # s = (w x e).cr / |cr|^2
    we = (w[1]*e[2]-w[2]*e[1], w[2]*e[0]-w[0]*e[2], w[0]*e[1]-w[1]*e[0])
    return F(sum(a * b for a, b in zip(we, cr)), sum(a * a for a in cr))

if __name__ == '__main__':
    n = len(L)
    S = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                S[i][j] = inter(i, j)
    with open('tables.txt', 'w') as f:
        f.write(f'{n}\n')
        for (p, d) in L:
            pts = lines[(p, d)]
            f.write(f'{len(pts)} ' + ' '.join(f'{idx[r]} {float(param(p, d, r))!r}' for r in pts) + '\n')
        for i in range(n):
            f.write(' '.join('nan' if s is None else repr(float(s)) for s in S[i]) + '\n')
    pickle.dump((L, lines, S), open('tables.pkl', 'wb'))
    print(n, sum(len(v) == 3 for v in lines.values()), 'three-point lines')
