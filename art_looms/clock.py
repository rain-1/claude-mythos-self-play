"""clock.py -- the Edwards pencil x^2+y^2 = 1 + d x^2 y^2 as a medallion carpet.
Every knot of the field lies on exactly one curve (d) at exactly one time (t)."""
import sys
import numpy as np
from scipy.special import ellipkinc, ellipk
from scipy.ndimage import binary_dilation
from carpet import *

D448 = -39081.0
D255 = 121665.0 / 121666.0


def coords(n):
    c = (np.arange(n) + 0.5) / n * 2 - 1
    x, y = np.meshgrid(c, -c)
    ax, ay = np.abs(x), np.abs(y)
    d = (ax**2 + ay**2 - 1) / (ax**2 * ay**2)
    t0 = ellipkinc(np.arcsin(ax), d) / (4 * ellipk(d))
    t = np.where(x > 0, np.where(y > 0, t0, 0.5 - t0), np.where(y > 0, 1 - t0, 0.5 + t0))
    s = np.sqrt(1 / (1 + np.sqrt(1 - d)))
    return x, y, d, t, s


def edges(a):
    e = np.zeros(a.shape, bool)
    e[:, :-1] |= a[:, :-1] != a[:, 1:]
    e[:-1, :] |= a[:-1, :] != a[1:, :]
    return e


WARM = [(RED, IV), (WINE, SAF), (RED, ROSE), (AUB, APR), (WINE, IV), (RED, SAF)]
COOL = [(IND, SKY), (BLUE, IV), (TEAL, CAM), (IND, IV), (BLUE, SKY), (IND, CAM)]


def field(n, Nb=20, H=48):
    x, y, d, t, s = coords(n)
    b = np.floor(s * Nb).astype(int)
    j = np.floor(t * H + 1e-9).astype(int) % H
    ch = (b + j) % 2
    # the four petals of the quatrefoil: between the 12-torsion and the 6- or 3-torsion
    j12 = (j * 12) // H                       # which twelfth of the day
    petal = np.isin(j12, [1, 4, 7, 10])
    grp = (b // 2) % 6
    k = np.where(petal, np.array(WARM)[grp, ch], np.array(COOL)[grp, ch]).astype(np.uint8)
    # outlines between panes
    e = edges(b) | edges(j)
    k[e] = WAL
    # the quatrefoil itself: four unit semicircles = every point of order 3, 6, 12
    q = np.zeros_like(e)
    for cx, cy in ((0, 1), (0, -1), (1, 0), (-1, 0)):
        r = np.hypot(x - cx, y - cy)
        q |= np.abs(r - 1) < 2.2 / n
    k[binary_dilation(q, iterations=1)] = WAL
    k[q] = WHT
    # Ed448 (untwisted Edwards, d = -39081): the star at the centre
    a = edges((d > D448).astype(int))
    a = binary_dilation(a, iterations=1)
    k[binary_dilation(a, iterations=1)] = BLK
    k[a] = SAF
    return k, (x, y, d, t, s)


def gul(p, d, c_pt, c_bg, mag=2):
    """affine points of x^2+y^2 = 1 + d x^2 y^2 over F_p, origin in the middle"""
    r = np.arange(p) - p // 2
    X, Y = np.meshgrid(r % p, (-r) % p)
    on = (X * X + Y * Y - 1 - d * X * X % p * Y * Y) % p == 0
    g = np.where(on, c_pt, c_bg).astype(np.uint8)
    return np.repeat(np.repeat(g, mag, 0), mag, 1), int(on.sum())


def reciprocal(k, t, c1, c2, period=12):
    """minor border: reciprocal sawtooth"""
    h, w = k.shape
    y, x = np.mgrid[0:h, 0:w]
    dist = np.minimum(np.minimum(y, h - 1 - y), np.minimum(x, w - 1 - x))
    along = np.where((dist == y) | (dist == h - 1 - y), x, y)
    tri = np.abs((along % period) - period / 2) * 2 / period * (t - 4) + 2
    m = dist < t
    k[m] = np.where(dist[m] < tri[m], c1, c2)
    return k[t:-t, t:-t]


def build(F=1440):
    kf, info = field(F)
    B = 230
    n = F + 2 * B
    k = np.full((n + 2 * 14, n), IV, np.uint8)
    inner = kilim_end(k, 14, [RED, IV, IND, IV, SAF, IND, RED])
    v = frame(inner, 6, WINE)
    v = barber(v, 8, IV, IND)
    v = frame(v, 3, RED)
    v = reciprocal(v, 30, SAF, WINE)
    v = frame(v, 3, IV)
    main = v
    Wm = 130
    main[:Wm, :] = IND; main[-Wm:, :] = IND; main[:, :Wm] = IND; main[:, -Wm:] = IND
    v = main[Wm:-Wm, Wm:-Wm]
    v = frame(v, 3, IV)
    v = reciprocal(v, 30, SKY, IND)
    v = frame(v, 3, IV)
    v = barber(v, 8, IV, RED)
    rest = v.shape[0] - F
    assert rest >= 4 and rest % 2 == 0, rest
    v = frame(v, rest // 2 - 2, IV) if rest // 2 - 2 > 0 else v
    v = frame(v, 2, RED)           # Curve25519: at this knot count, the edge of the field
    v[:] = kf
    # guls in the main border: the same equation over F_53, d = 2, 3, 4, ...
    p, mag = 37, 3
    cell = p * mag
    side = main.shape[0]
    m = (Wm - cell) // 2
    ncell = (side - 2 * m) // (cell + 10)
    pos = np.linspace(m, side - m - cell, ncell).astype(int)
    ring = [(m, x) for x in pos] + [(y, side - m - cell) for y in pos[1:]] + \
           [(side - m - cell, x) for x in pos[::-1][1:]] + [(y, m) for y in pos[::-1][1:-1]]
    cols = [(SAF, WINE), (IV, RED), (SKY, AUB), (APR, WINE), (IV, TEAL), (SAF, RED)]
    counts = []
    for i, (yy, xx) in enumerate(ring):
        d = 2 + i % 35
        cp, cb = cols[i % len(cols)]
        g, cnt = gul(p, d, cp, cb, mag)
        counts.append((d, cnt))
        main[yy - 2:yy + cell + 2, xx - 2:xx + cell + 2] = IV
        main[yy:yy + cell, xx:xx + cell] = g
    # woven inscriptions
    for txt, top in (("x2 + y2 = 1 + d x2 y2", True), ("MYTHOS 5.2   DAY 1   4 XII 2026", False)):
        tm = text_mask(txt)
        th, tw = tm.shape
        pad = np.zeros((th + 6, tw + 12), bool); pad[3:3 + th, 6:6 + tw] = tm
        y0 = 14 + 6 + 8 + 3 + (30 - pad.shape[0]) // 2
        if not top:
            y0 = k.shape[0] - y0 - pad.shape[0]
        x0 = (n - pad.shape[1]) // 2
        k[y0:y0 + pad.shape[0], x0:x0 + pad.shape[1]] = np.where(pad, IND, IV)
    return k, counts


if __name__ == "__main__":
    s = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    k, counts = build()
    print(k.shape, counts[:8], len(counts))
    size = 4096 if s == 2 else 2048
    im = render(k, s=s, size=size, seed=1)
    im.save("clock_proof.png" if s == 1 else "the_clock_that_is_almost_a_square.png")
    if s == 1:
        im.resize((1024, 1024), Image.LANCZOS).save("clock_small.png")
        im.crop((560, 560, 1560, 1560)).save("clock_crop.png")
