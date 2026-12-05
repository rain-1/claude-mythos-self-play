"""Census of the 2-isogeny graph on all j-invariants of F_p.

Vertices: the p elements j of F_p (one per elliptic curve up to twist).
Edges:    j -- j' whenever Phi_2(j, j') = 0 in F_p (a rational isogeny of degree 2).
Every ordinary component is a "volcano" (Kohel; Fouquet-Morain): a rim (a cycle,
a pair, or a single curve) from which binary trees hang down to a floor.
"""
import sys, json
import numpy as np


def phi2_roots(p):
    """nbr[j] = sorted list of j' in F_p with Phi_2(j', j) = 0 (with multiplicity dropped)."""
    X = np.arange(p, dtype=np.int64)
    X2 = X * X % p
    X3 = X2 * X % p
    c1488, c162000, c407, c8748, c157 = (1488 % p, 162000 % p, 40773375 % p,
                                         8748000000 % p, 157464000000000 % p)
    nbr = []
    mult = []
    for j in range(p):
        j2 = j * j % p
        j3 = j2 * j % p
        v = (X3 + j3 - X2 * j2 + c1488 * (X2 * j + X * j2) - c162000 * (X2 + j2)
             + c407 * X * j + c8748 * (X + j) - c157) % p
        r = np.nonzero(v == 0)[0]
        nbr.append([int(a) for a in r])
        # multiplicity of each root (derivative test) -- used only for reporting
        d = (3 * X2 - 2 * X * j2 + c1488 * (2 * X * j + j2) - 2 * c162000 * X + c407 * j + c8748) % p
        mult.append([2 if d[a] == 0 else 1 for a in r])
    return nbr, mult


def traces(p):
    """|t| for the curve with invariant j (t = p + 1 - #E; the twist has -t)."""
    chi = np.zeros(p, dtype=np.int64)
    sq = np.unique(np.arange(1, p, dtype=np.int64) ** 2 % p)
    chi[:] = -1
    chi[sq] = 1
    chi[0] = 0
    X = np.arange(p, dtype=np.int64)
    X3 = X * X % p * X % p
    T = np.zeros(p, dtype=np.int64)
    for j in range(p):
        if j == 0:
            a, b = 0, 1
        elif j == 1728 % p:
            a, b = 1, 0
        else:
            k = j * pow((1728 - j) % p, p - 2, p) % p
            a, b = 3 * k % p, 2 * k % p
        T[j] = abs(int(chi[(X3 + a * X + b) % p].sum()))
    return T


def components(p):
    nbr, mult = phi2_roots(p)
    T = traces(p)
    seen = np.zeros(p, bool)
    comps = []
    for s in range(p):
        if seen[s]:
            continue
        stack, verts = [s], []
        seen[s] = True
        while stack:
            v = stack.pop()
            verts.append(v)
            for w in nbr[v]:
                if not seen[w]:
                    seen[w] = True
                    stack.append(w)
        vs = set(verts)
        adj = {v: [w for w in nbr[v] if w != v] for v in verts}
        loops = [v for v in verts if v in nbr[v]]
        # level = distance to the nearest leaf (degree <= 1); rim = highest level
        level = {}
        frontier = [v for v in verts if len(adj[v]) <= 1]
        if not frontier:                       # a pure cycle: everything is rim
            level = {v: 0 for v in verts}
        else:
            for v in frontier:
                level[v] = 0
            while frontier:
                nxt = []
                for v in frontier:
                    for w in adj[v]:
                        if w not in level:
                            level[w] = level[v] + 1
                            nxt.append(w)
                frontier = nxt
        depth = max(level.values())
        rim = sorted(v for v in verts if level[v] == depth)
        nedges = sum(len(adj[v]) for v in verts) // 2
        comps.append(dict(verts=sorted(verts), adj={int(k): v for k, v in adj.items()},
                          level={int(k): int(v) for k, v in level.items()}, depth=int(depth),
                          rim=rim, t=int(T[s]), ss=bool(T[s] % p == 0), loops=loops,
                          tree=(nedges == len(verts) - 1), n=len(verts)))
    return comps, T


if __name__ == "__main__":
    p = int(sys.argv[1])
    comps, T = components(p)
    from collections import Counter
    c = Counter()
    for k in comps:
        kind = ("ss " if k["ss"] else "") + f"d{k['depth']} rim{len(k['rim'])}" + ("" if k["tree"] or len(k["rim"]) > 2 else " cyc?")
        c[(kind, k["n"])] += 1
    print("p =", p, " components:", len(comps), " largest:", max(k["n"] for k in comps))
    for (kind, n), m in sorted(c.items()):
        print(f"  {kind:16s} n={n:4d}  x{m}")
    if len(sys.argv) > 2:
        json.dump(comps, open(sys.argv[2], "w"))
