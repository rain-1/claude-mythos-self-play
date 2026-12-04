"""ssgraph.py -- the supersingular 2-isogeny graph over F_{p^2}, p = 1019 (the kind of graph
SQIsign walks in).  Vertices = supersingular j-invariants; edges = roots of the modular
polynomial Phi_2(j, Y), found by brute force over all p^2 field elements."""
import json, sys
import numpy as np
p = 1019
assert p % 4 == 3 and all(p % k for k in range(2, 32))
C = dict(c22=-1, c21=1488, c20=-162000, c11=40773375, c10=8748000000, c00=-157464000000000)
def phi_int(X, Y):
    return (X**3 + Y**3 - X * X * Y * Y + 1488 * (X * X * Y + X * Y * Y) - 162000 * (X * X + Y * Y)
            + 40773375 * X * Y + 8748000000 * (X + Y) - 157464000000000)
assert phi_int(1728, 1728) == 0 and phi_int(1728, 287496) == 0 and phi_int(0, 54000) == 0

# F_{p^2} = F_p[i], i^2 = -1; elements as (re, im) int64 arrays
def mul(a, b):
    return ((a[0] * b[0] - a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)
def add(*xs):
    return (sum(x[0] for x in xs) % p, sum(x[1] for x in xs) % p)
def sc(c, a):
    return (c % p * a[0] % p, c % p * a[1] % p)
re, im = np.meshgrid(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64), indexing="ij")
Y = (re.ravel(), im.ravel()); Y2 = mul(Y, Y); Y3 = mul(Y2, Y)
one = (np.ones_like(Y[0]), np.zeros_like(Y[0]))

def neighbours(j):
    X = (np.int64(j[0]), np.int64(j[1])); X2 = mul(X, X); X3 = mul(X2, X)
    # Phi as a cubic in Y: Y^3 + a2 Y^2 + a1 Y + a0
    a2 = add(sc(-1, X2), sc(1488, X), sc(-162000, (1, 0)))
    a1 = add(sc(1488, X2), sc(40773375, X), sc(8748000000, (1, 0)))
    a0 = add(X3, sc(-162000, X2), sc(8748000000, X), sc(-157464000000000, (1, 0)))
    v = add(Y3, mul(a2, Y2), mul(a1, Y), sc(1, (a0[0] * one[0], a0[1] * one[0])))
    idx = np.where((v[0] == 0) & (v[1] == 0))[0]
    out = []
    for t in idx:
        y = (int(Y[0][t]), int(Y[1][t]))
        # multiplicity from the derivatives 3Y^2 + 2 a2 Y + a1 and 6Y + 2 a2
        y2 = mul(y, y)
        d1 = add(sc(3, y2), sc(2, mul(a2, y)), a1)
        d2 = add(sc(6, y), sc(2, a2))
        m = 1 + (d1 == (0, 0)) + (d1 == (0, 0) and d2 == (0, 0))
        out += [y] * m
    assert len(out) == 3, (j, out)
    return out

G, todo = {}, [(1728 % p, 0)]
while todo:
    j = todo.pop()
    if j in G: continue
    G[j] = neighbours(j)
    todo += [y for y in G[j] if y not in G]
V = sorted(G)
rational = [j for j in V if j[1] == 0]
print("p =", p, " vertices:", len(V), " expected:", p // 12 + {1: 0, 5: 1, 7: 1, 11: 2}[p % 12],
      " rational j:", len(rational))
# BFS depth from 1728
depth = {(1728 % p, 0): 0}; q = [(1728 % p, 0)]
for j in q:
    for y in G[j]:
        if y not in depth:
            depth[y] = depth[j] + 1; q.append(y)
print("layers:", np.bincount(list(depth.values())).tolist())
E = sum(len(v) for v in G.values())
print("directed edges:", E, " loops:", sum(y == j for j in G for y in G[j]))
json.dump({"p": p, "G": [[list(j), [list(y) for y in G[j]]] for j in V]}, open(__file__.replace("ssgraph.py", "ssgraph.json"), "w"))
