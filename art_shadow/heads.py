"""Which One Is Six?  Two shadow puppets, both the number six.

Left:  von Neumann's six = {0,1,2,3,4,5}: a head whose skull holds the heads of 0..5, each of
       which holds its own smaller numbers: 2^6 = 64 heads.
Right: Zermelo's six = {five} = {{four}} ...: a head that holds one head that holds one head:
       7 heads.  Zero is the same in both: an empty skull, i.e. plain lamp light.
A head's dye is the number it is (0 saffron ... 6 crimson) and the studs pierced along the
back of its skull count that number.
"""
import sys
import numpy as np
from screen import *

SC = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
OUT = sys.argv[2] if len(sys.argv) > 2 else 'heads.png'
W, H = int(4096 * SC), int(3072 * SC)
rng = np.random.default_rng(6)
DYE = [SAFFRON, ROSE, TURQ, EMERALD, ULTRA, VIOLET, CRIMSON]
WIN_R, WIN_C = 0.86, (-0.05, -0.03)
BND_R, BND_C = 1.24, (0.13, 0.13)


def arc(a0, a1, n=60):
    t = np.radians(np.linspace(a0, a1, n))
    return list(zip(np.cos(t), np.sin(t)))


FACE = [(1.00, -0.16), (1.07, 0.02), (1.05, 0.14), (1.17, 0.34), (1.31, 0.52), (1.12, 0.60),
        (1.15, 0.70), (1.05, 0.76), (1.13, 0.86), (1.03, 0.94), (1.07, 1.10), (0.86, 1.24)]


def outline(bust):
    pts = arc(-90, -22, 30)
    face = chaikin([pts[-1]] + FACE, 3, closed=False)
    pts += face[1:]
    if bust:
        pts += chaikin([(0.86, 1.24), (0.42, 1.20), (0.30, 1.50), (0.32, 1.80)], 2, closed=False)[1:]
        pts += [(-0.50, 1.80)]
        pts += chaikin([(-0.50, 1.80), (-0.44, 1.40), (-0.52, 1.08), (-0.50, 0.87)], 2, closed=False)[1:]
        pts += arc(120, 270, 70)
    else:
        pts += chaikin([(0.86, 1.24), (0.48, 1.12), (0.16, 0.99)], 2, closed=False)[1:]
        pts += arc(98, 270, 80)
    return pts


OUT_PLAIN, OUT_BUST = outline(False), outline(True)


def pack(radii, seed):
    """Positions of circles (relative radii) in the unit disc, as large as they will go."""
    k = len(radii)
    r = np.asarray(radii, float)
    if k == 1:
        return np.zeros((1, 2)), np.array([0.985])
    g = np.random.default_rng(seed)
    best = None
    for trial in range(40):
        p = g.normal(0, 0.3, (k, 2))
        lo, hi = 0.0, 1.0 / r.max()
        s = 0.5 / np.sqrt((r ** 2).sum())
        ok_s, ok_p = 0, None
        for it in range(26):
            rr = r * s
            q = p.copy()
            for _ in range(400):
                moved = False
                for i in range(k):
                    for j in range(i + 1, k):
                        d = q[j] - q[i]
                        dist = np.hypot(*d) + 1e-12
                        ov = rr[i] + rr[j] - dist
                        if ov > 1e-4:
                            q[i] -= d / dist * ov / 2
                            q[j] += d / dist * ov / 2
                            moved = True
                    dist = np.hypot(*q[i])
                    if dist + rr[i] > 1.0 + 1e-4:
                        q[i] *= (1.0 - rr[i]) / dist
                        moved = True
                if not moved:
                    break
            if not moved:
                ok_s, ok_p, p, lo = s, q, q, s
            else:
                hi = s
            s = (lo + hi) / 2
        if ok_p is not None and (best is None or ok_s > best[0]):
            best = (ok_s, ok_p)
    s, p = best
    return p, r * s * 0.975


_layout = {}


def layout(kids, key):
    if key not in _layout:
        w = [nodes(k) ** 0.42 for k in kids]
        _layout[key] = pack(w, hash(key) % 1000)
    return _layout[key]


# a set is a tuple of sets; `num` is the number it claims to be
def vn(n):
    return ('vn', n, tuple(vn(k) for k in range(n)))


def ze(n):
    return ('ze', n, (ze(n - 1),) if n else ())


def nodes(s):
    return 1 + sum(nodes(k) for k in s[2])


count = [0]


def head(hd, cx, cy, u, f, s, bust=False):
    kind, n, kids = s
    count[0] += 1
    T = lambda p: [(cx + f * x * u, cy + y * u) for x, y in p]
    seam = max(0.9 * SC ** 0.5, 0.020 * u)
    hd.poly(T(OUT_BUST if bust else OUT_PLAIN), DYE[n], seam)
    wx, wy, wr = cx + f * WIN_C[0] * u, cy + WIN_C[1] * u, WIN_R * u
    hd.disc(wx, wy, wr, CLEAR if not kids else PARCH, seam * 0.8)
    if u > 9:
        # eye: an almond hole with a seam pupil
        ex, ey = cx + f * 0.935 * u, cy + 0.17 * u
        eye = chaikin([(-0.085, 0.0), (0.0, -0.05), (0.085, 0.0), (0.0, 0.035)], 2)
        hd.poly([(ex + f * a * u, ey + b * u) for a, b in eye], CLEAR)
        if u > 30:
            hd.disc(ex + f * 0.012 * u, ey - 0.004 * u, 0.026 * u, SEAM)
            # lips: a slit
            hd.line([(cx + f * 1.075 * u, cy + 0.775 * u), (cx + f * 0.98 * u, cy + 0.79 * u)], SEAM, seam * 0.7)
    if u > 16 and n:
        # studs: n holes along the rim at the back of the skull
        for i in range(n):
            a = np.radians(200 + (i - (n - 1) / 2) * 7.5)
            hd.disc(wx + f * np.cos(a) * (wr + 0.085 * u), wy + np.sin(a) * (wr + 0.085 * u), 0.030 * u, CLEAR)
    if kids:
        pos, rad = layout(kids, (kind, n))
        for k, p, r in zip(kids, pos, rad):
            cu = r * wr / BND_R
            head(hd, wx + f * (p[0] * wr - BND_C[0] * cu), wy + p[1] * wr - BND_C[1] * cu, cu, f, k)


def gown(hd, cx, cy, u, f, dye, trim):
    T = lambda p: [(cx + f * x * u, cy + y * u) for x, y in p]
    body = chaikin([(0.38, 1.66), (0.75, 1.86), (1.25, 2.10), (1.55, 2.60), (1.62, 3.4), (-1.75, 3.4),
                    (-1.70, 2.55), (-1.40, 2.05), (-0.85, 1.84), (-0.50, 1.66)], 3)
    hd.poly(T(body), dye, 0.022 * u)
    # collar
    col = chaikin([(0.44, 1.60), (0.62, 1.84), (0.0, 2.02), (-0.66, 1.84), (-0.56, 1.60), (-0.05, 1.74)], 3)
    hd.poly(T(col), trim, 0.018 * u)
    # pierced rows on the gown (ornament)
    for row in range(9):
        y = 2.16 + row * 0.125
        half = 0.9 + 0.55 * min(1.0, (y - 2.0) / 0.6)
        m = int(2 * half / 0.115)
        for i in range(m):
            x = -half - 0.08 + (i + 0.5 * (row % 2)) * 0.115
            if -1.62 + 0.25 * max(0, 2.6 - y) < x < 1.50 - 0.5 * max(0, 2.6 - y):
                px, py = cx + f * x * u, cy + y * u
                if py < H - 150 * SC:
                    hd.disc(px, py, (0.020 if row % 3 else 0.031) * u, CLEAR)


def arm(hd, sx, sy, u, f, ang1, ang2, dye):
    """Jointed arm from a shoulder; returns the hand point (for the rod)."""
    L1, L2, wd = 1.05 * u, 0.95 * u, 0.12 * u
    a1, a2 = np.radians(ang1), np.radians(ang2)
    ex, ey = sx + f * L1 * np.cos(a1), sy + L1 * np.sin(a1)
    hx, hy = ex + f * L2 * np.cos(a2), ey + L2 * np.sin(a2)

    def limb(x0, y0, x1, y1, w0, w1, col):
        d = np.array([x1 - x0, y1 - y0]); d /= np.hypot(*d)
        nrm = np.array([-d[1], d[0]])
        pts = [(x0 + nrm[0] * w0, y0 + nrm[1] * w0), (x1 + nrm[0] * w1, y1 + nrm[1] * w1),
               (x1 - nrm[0] * w1, y1 - nrm[1] * w1), (x0 - nrm[0] * w0, y0 - nrm[1] * w0)]
        hd.poly(pts, col, 0.016 * u)
        hd.disc(x0, y0, w0, col, 0.016 * u)
        hd.disc(x1, y1, w1, col, 0.016 * u)
    limb(sx, sy, ex, ey, wd, wd * 0.8, dye)
    limb(ex, ey, hx, hy, wd * 0.8, wd * 0.55, dye)
    # bangles (holes) and joint pins
    for t in (0.72, 0.80):
        hd.disc(ex + (hx - ex) * t, ey + (hy - ey) * t, 0.028 * u, CLEAR)
    hd.disc(sx, sy, 0.035 * u, SEAM)
    hd.disc(ex, ey, 0.030 * u, SEAM)
    # hand: palm and a pointing finger
    d = np.array([hx - ex, hy - ey]); d /= np.hypot(*d)
    nrm = np.array([-d[1], d[0]])
    fx, fy = hx + d[0] * 0.34 * u, hy + d[1] * 0.34 * u
    hd.line([(hx, hy), (fx, fy)], SEAM, 0.075 * u)
    hd.line([(hx, hy), (fx, fy)], PARCH, 0.045 * u)
    hd.disc(hx, hy, 0.085 * u, PARCH, 0.016 * u)
    return hx, hy


def main():
    u = 640 * SC
    cy = 990 * SC
    lx, rx = 1010 * SC, 3086 * SC
    hd = Hide(W, H, 2)
    rods = Hide(W, H, 1)
    for cx, f, s, dye, trim, angs in ((lx, 1, vn(6), ULTRA, SAFFRON, (48, -62)),
                                      (rx, -1, ze(6), EMERALD, ROSE, (60, -30))):
        gown(hd, cx, cy, u, f, dye, trim)
        c0 = count[0]
        head(hd, cx, cy, u, f, s, bust=True)
        print(s[0], 'heads:', count[0] - c0)
        rods.line([(cx - f * 0.1 * u, cy + 1.9 * u), (cx - f * 0.3 * u, H + 50)], (0.16, 0.12, 0.10), 22 * SC)
    T = leather(hd.array(), rng, 1.0)
    T = blur3(T, 1.1 * SC)
    R = blur3(rods.array(), 7 * SC)
    # rods are behind the puppets: they only show through translucent hide and in the open
    T = T * R
    # the log the puppets are planted in
    y = np.mgrid[0:H, 0:W][0].astype(np.float32)
    edge = (H - 120 * SC) + 9 * SC * noise(1, W, 120 * SC, rng)[0][None, :]
    logm = np.clip((y - edge) / (2.5 * SC), 0, 1)
    T = T * (1 - (1 - np.array([0.030, 0.016, 0.010], np.float32)) * logm[..., None])
    light = lamp(H, W, 2048 * SC, 1450 * SC, 1600 * SC, 1.2)[..., None] * np.array([1.0, 0.85, 0.58], np.float32) * 1.6
    img = develop(light * T, cloth(H, W, rng), rng, exposure=1.0, glow=0.16)
    img.save(OUT)
    print('saved', OUT)


if __name__ == '__main__':
    main()
