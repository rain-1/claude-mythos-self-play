"""fair.py -- RSA as a fairground: the squaring map x -> x^2 on the 3120 units mod 3233 = 61*53.
Every bulb is one unit.  A rim is a cycle of the map; each rim bulb carries the 15 numbers
that fall onto it in one or two squarings (3 arms, 4 twigs each: every square has exactly four
square roots).  15 wheels of twelve, three of four, one of two, and the star of the number 1,
whose two red arms are the square roots of 1 that factor N."""
import sys
from math import gcd, pi, sin, cos
import numpy as np
from neon import *

N, P, Q = 3233, 61, 53
units = [x for x in range(1, N) if gcd(x, N) == 1]
sq = {x: x * x % N for x in units}
pre = {x: [] for x in units}
for x, y in sq.items():
    pre[y].append(x)
# cyclic nodes: x with x in its own forward orbit
def cyc(x):
    y = sq[x]
    for _ in range(64):
        if y == x: return True
        y = sq[y]
    return False
cyclic = {x for x in units if cyc(x)}
cycles, seen = [], set()
for x in sorted(cyclic):
    if x in seen: continue
    c = [x]
    while sq[c[-1]] != x: c.append(sq[c[-1]])
    seen.update(c); cycles.append(c)
cycles.sort(key=lambda c: (-len(c), c[0]))


def wheel(S, cyc_, cx, cy, R, rim, arm, twig, special=False):
    u = S.u
    n = len(cyc_)
    count = 0
    ring = []
    for i, c in enumerate(cyc_):
        a = -pi / 2 + 2 * pi * i / max(n, 1)
        r0 = R if n > 1 else 0
        ring.append((cx + r0 * cos(a), cy + r0 * sin(a), a, c))
    if n > 2:
        S.tube([(x, y) for x, y, _, _ in ring] + [ring[0][:2]], rim, w=5)
    elif n == 2:
        S.tube([ring[0][:2], ring[1][:2]], rim, w=5)
    for x, y, a, c in ring:
        if n > 1:
            S.strut([(cx, cy), (x, y)], w=2)
        kids = [k for k in pre[c] if k not in cyclic]
        spread = 0.5 if n > 2 else (1.1 if n == 2 else 2 * pi / 3)
        for j, k in enumerate(kids):
            b = a + (j - (len(kids) - 1) / 2) * spread
            L1 = R * (0.30 if n > 1 else 0.55)
            x1, y1 = x + L1 * cos(b), y + L1 * sin(b)
            col = arm
            if special:
                col = "red" if gcd(k - 1, N) not in (1, N) else "white"
            S.tube([(x, y), (x1, y1)], col, w=3.2)
            g = pre[k]
            for m, t in enumerate(g):
                e = b + (m - (len(g) - 1) / 2) * (0.30 if n > 1 else 0.42)
                L2 = R * (0.20 if n > 1 else 0.38)
                x2, y2 = x1 + L2 * cos(e), y1 + L2 * sin(e)
                S.tube([(x1, y1), (x2, y2)], twig, w=2, core=False)
                S.bulb(x2, y2, twig, r=2.6); count += 1
                assert not pre[t]
            S.bulb(x1, y1, "warm", r=3.6); count += 1
        S.bulb(x, y, "white", r=5.2 if n > 1 else 8); count += 1
    return count


def build(size):
    S = Sign(size)
    u = S.u
    hz = 0.76 * size
    total = 0
    twelve = [c for c in cycles if len(c) == 12]
    small = [c for c in cycles if len(c) < 12]
    assert len(twelve) == 15 and sorted(map(len, small)) == [1, 2, 4, 4, 4]
    rows = [  # (count, radius, centre height above horizon, x offset, colours)
        (5, 128, 400, 0, ("cyan", "blue", "mint")),
        (5, 92, 800, 1, ("pink", "violet", "red")),
        (5, 64, 1130, 2, ("green", "mint", "yellow")),
    ]
    it = iter(twelve)
    for cnt, R, hgt, off, (rim, arm, twig) in rows:
        for i in range(cnt):
            cx = ((i + 0.5) / 5, (i + 1) / 6, 0.04 + (i + 0.72) / 5.4)[off] * size
            cy = hz - hgt * u
            # tower: A-frame to the ground
            w = R * u * 0.55
            S.strut([(cx - w, hz), (cx, cy), (cx + w, hz)], w=5)
            for f in (0.35, 0.6, 0.82):
                S.strut([(cx - w * f, cy + (hz - cy) * f), (cx + w * f, cy + (hz - cy) * f)], w=2)
                S.bulb(cx, cy + (hz - cy) * f, "amber", r=2.2)
            total += wheel(S, next(it), cx, cy, R * u, rim, arm, twig)
    # the small rides on the shore
    one = next(c for c in small if len(c) == 1)
    two = next(c for c in small if len(c) == 2)
    fours = [c for c in small if len(c) == 4]
    spots = [(0.50, one, 70, "amber", "white", "amber", True), (0.085, fours[0], 44, "orange", "amber", "yellow", False),
             (0.29, two, 40, "orange", "amber", "yellow", False), (0.71, fours[1], 44, "orange", "amber", "yellow", False),
             (0.915, fours[2], 44, "orange", "amber", "yellow", False)]
    for fx, c, R, rim, arm, twig, sp in spots:
        cx, cy = fx * size, hz - (R * 1.75 + 10) * u
        S.strut([(cx, hz), (cx, cy)], w=5)
        total += wheel(S, c, cx, cy, R * u, rim, arm, twig, special=sp)
    # string of lamps along the quay
    for x in np.arange(0.01, 1.0, 0.0125) * size:
        S.bulb(x, hz - 6 * u, "warm", r=1.6)
    assert total == len(units), (total, len(units))
    return S, hz / size


if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
    S, hz = build(size)
    one_roots = sorted(pre[1])
    print("cycles:", sorted(map(len, cycles)), "bulbs:", len(units), "square roots of 1:", one_roots,
          [gcd(r - 1, N) for r in one_roots])
    im = render(S, back="sky", horizon=hz, seed=2, wet=0.75)
    im.save("proof_fair.png" if size < 4096 else "every_square_has_four_roots.png")
