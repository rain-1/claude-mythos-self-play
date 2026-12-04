"""atlas.py -- isogenies (post-quantum without lattices): the supersingular 2-isogeny graph
over F_{1019^2}.  86 bulbs = the 86 supersingular curves, three tubes at each.  Centre: j = 1728,
where everybody starts; ring k = the curves k steps away.  Cyan: one shortest way out to each
curve.  Pink: every other isogeny -- each closes a loop, and a loop is an endomorphism, the thing
an attacker needs.  Amber bulbs: curves defined over F_1019 itself.  Yellow: one walk of 12 steps."""
import json, os, sys, random
from math import pi, sin, cos, atan2
import numpy as np
from neon import *

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "math", "ssgraph.json")))
p = D["p"]
G = {tuple(j): [tuple(y) for y in ys] for j, ys in D["G"]}
root = (1728 % p, 0)
conj = lambda j: (j[0], (-j[1]) % p)

def layout():
    depth = {root: 0}; q = [root]; par = {}
    for j in q:
        for y in sorted(G[j]):
            if y not in depth:
                depth[y] = depth[j] + 1; par[y] = j; q.append(y)
    kids = {j: [] for j in G}
    for y, j in par.items():
        kids[j].append(y)
    leaves = {}
    for j in reversed(q):
        leaves[j] = max(1, sum(leaves[k] for k in kids[j]))
    ang = {}
    def place(j, a0, a1):
        ang[j] = (a0 + a1) / 2
        a = a0
        for k in kids[j]:
            w = (a1 - a0) * leaves[k] / sum(leaves[c] for c in kids[j])
            place(k, a, a + w); a += w
    place(root, -pi, pi)
    return depth, ang, par

def build(size):
    S = Sign(size); u = S.u
    depth, ang, par = layout()
    cx, cy, R = 0.5 * size, 0.455 * size, 0.385 * size
    dm = max(depth.values())
    pos = {j: (cx + R * (depth[j] / dm) ** 0.85 * sin(ang[j]), cy - R * (depth[j] / dm) ** 0.85 * cos(ang[j])) for j in G}
    for k in range(1, dm + 1):
        r = R * (k / dm) ** 0.85
        S.tube([(cx + r * cos(t), cy + r * sin(t)) for t in np.linspace(0, 2 * pi, 181)], (30, 26, 70), w=1.5, core=False)
    und = {}
    for j in G:
        for y in G[j]:
            if y != j:
                und[tuple(sorted((j, y)))] = und.get(tuple(sorted((j, y))), 0) + 1
    tree = {tuple(sorted((y, j))) for y, j in par.items()}
    for e in und:
        if e not in tree:
            S.tube([pos[e[0]], pos[e[1]]], (200, 40, 130), w=2.0, core=False)
    for e in tree:
        S.tube([pos[e[0]], pos[e[1]]], "cyan", w=5.5)
    # the loop at 1728
    S.tube([(cx + 26 * u * cos(t), cy - 30 * u + 26 * u * sin(t)) for t in np.linspace(0, 2 * pi, 40)], "pink", w=2.6)
    # one non-backtracking walk of 12 steps
    rnd = random.Random(8)
    walk = [root]
    while len(walk) < 13:
        opts = [y for y in G[walk[-1]] if y != walk[-1] and (len(walk) < 2 or y != walk[-2])]
        walk.append(rnd.choice(opts))
    S.tube([pos[j] for j in walk], "yellow", w=6.5)
    for j in G:
        rat = j[1] == 0
        S.bulb(*pos[j], "amber" if rat else "white", r=9 if rat else 7.5)
    S.bulb(*pos[root], "red", r=14)
    S.bulb(*pos[walk[-1]], "yellow", r=14)
    return S, dict(vertices=len(G), links=len(und), tree=len(tree),
                   loops_closed=len(und) - len(tree), walk=[list(j) for j in walk], dm=dm)

if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 2048
    S, info = build(size)
    print(info)
    render(S, back="wall", horizon=0.86, seed=8, wet=0.7, ambient=0.14).save("everybody_starts_at_1728.png")
