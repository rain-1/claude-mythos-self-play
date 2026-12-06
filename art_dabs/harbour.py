"""The Harbour That Factors Twenty-One  --  Shor's algorithm as a harbour, painted in dabs.

The mole has Q = 128 arches, numbered x = 0..127 from the west.  Arch x carries the colour of
2^x mod 21 (six colours: 1, 2, 4, 8, 16, 11) and only the arches of ONE colour are open.
The mole is an arc of radius R about the middle of the town quay; the quay is the Rowland
circle of that arc (diameter R), so the swell that passes the open arches comes to a focus
on the quay at the places  y = k Q / r  (one period of the pattern = Q bollards).
r = 6 is read from the spacing; 2^3 = 8, gcd(7, 21) = 7, gcd(9, 21) = 3.
"""
import sys
import numpy as np
import numba as nb
from math import sqrt, cos, sin, pi
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
import dabs

N_, A_ = 21, 2
Q = 128
LAM = 14.0                 # wavelength, world units
DEL = 2 * LAM              # arch pitch along the chord
R = 3000.0
OPEN_VALUE = 4             # the value that was "measured": arches with 2^x = 4 (mod 21) are open
vals = [pow(A_, x, N_) for x in range(Q)]
order = next(r for r in range(1, 100) if pow(A_, r, N_) == 1)
open_x = [x for x in range(Q) if vals[x] == OPEN_VALUE]
XS = (np.arange(Q) - (Q - 1) / 2) * DEL          # chord positions of arch centres
YS = np.sqrt(R * R - XS ** 2)

# screen mapping (unit square, y down): true ground-plane perspective
HOR = 0.085
A_P, B_P, K_P = 1118.0, 1564.0, 0.94


def to_screen(x, y, z=0.0):
    d = y + B_P
    return 0.5 + x * K_P / d, HOR + (A_P - z * K_P) / d


def to_world(sx, sy):
    d = A_P / np.maximum(sy - HOR, 1e-6)
    return (sx - 0.5) * d / K_P, d - B_P


@nb.njit(parallel=True, cache=True)
def field(wx, wy, sx_src, sy_src, k):
    H, W = wx.shape
    re = np.zeros((H, W), np.float32); im = np.zeros((H, W), np.float32)
    for i in nb.prange(H):
        for j in range(W):
            a = 0.0; b = 0.0
            for s in range(sx_src.shape[0]):
                dx = wx[i, j] - sx_src[s]; dy = wy[i, j] - sy_src[s]
                d = sqrt(dx * dx + dy * dy) + 1.0
                # obliquity: sources radiate toward the town
                ob = max(0.0, -dy / d)
                amp = ob / sqrt(d)
                a += amp * cos(k * d); b += amp * sin(k * d)
            re[i, j] = a; im[i, j] = b
    return re, im


def sources():
    sx, sy = [], []
    for x in open_x:
        for t in (-0.3, -0.1, 0.1, 0.3):          # an arch is 0.8 pitch wide
            cx = XS[x] + t * DEL
            sx.append(cx); sy.append(sqrt(R * R - cx * cx))
    return np.array(sx), np.array(sy)


if __name__ == '__main__':
    print('order of 2 mod 21 =', order, ' open arches:', len(open_x), open_x[:5])
    print('peaks at', [round(k * Q / order, 2) for k in range(order)])


# ================================================================= the picture
def lerp(a, b, t):
    return a + (b - a) * t


def ramp(t, stops):
    """piecewise-linear colour ramp; stops = [(t, (r,g,b)), ...]; t array."""
    t = np.asarray(t, np.float32)
    out = np.zeros(t.shape + (3,), np.float32)
    ts = [s[0] for s in stops]
    for k in range(3):
        out[..., k] = np.interp(t, ts, [s[1][k] for s in stops])
    return out


def shore_x(y):
    """half-width of the water at world depth y (below the mole)."""
    yy = np.clip(y, 0, 3000)
    circ = np.sqrt(np.maximum(1500.0 ** 2 - (yy - 1500.0) ** 2, 0))
    side = 1500 + (yy - 1500) * 0.32
    return np.where(yy < 1500, circ, side)


VALCOL = {1: (0.96, 0.93, 0.84), 2: (0.95, 0.74, 0.20), 4: (0.86, 0.25, 0.22),
          8: (0.25, 0.60, 0.42), 16: (0.22, 0.38, 0.78), 11: (0.62, 0.36, 0.70)}


def build(S, seed=3):
    rng = np.random.default_rng(seed)
    sy, sx = np.mgrid[0:S, 0:S].astype(np.float32)
    sx = (sx + 0.5) / S; sy = (sy + 0.5) / S
    wx, wy = to_world(sx, sy)
    rho = np.sqrt(wx ** 2 + wy ** 2)
    below = sy > HOR + 1e-4
    in_mole = rho < R
    water_in = below & in_mole & (np.abs(wx) < shore_x(wy)) & (wy > -1)
    head_x = np.where(wy < 2408, 1500 + (wy - 1500) * 0.32, 1790 + (wy - 2408) * 1.1)
    sea_out = below & (~in_mole) & (np.abs(wx) < head_x)
    sea_out |= below & (wy > 4300)
    land = below & ~water_in & ~sea_out

    M = np.zeros((S, S, 3), np.float32)
    # ---- sky
    t = np.clip(sy / HOR, 0, 1)
    sky = ramp(t, [(0, (0.60, 0.78, 0.93)), (0.55, (0.86, 0.88, 0.90)), (0.85, (0.99, 0.90, 0.74)), (1, (1.0, 0.86, 0.66))])
    warm = np.exp(-((sx - 0.22) / 0.30) ** 2)[..., None]
    sky = sky * (1 - 0.25 * warm) + 0.25 * warm * np.array([1.0, 0.93, 0.62], np.float32)
    # clouds: long flat strips
    cn = ndi.gaussian_filter(rng.normal(0, 1, (S // 8, S // 8)), (1.2, 7))
    cn = ndi.zoom(cn, 8, order=1)[:S, :S]; cn /= cn.std()
    cl = np.clip((cn - 0.9) * 1.2, 0, 1)[..., None] * (t[..., None] < 0.9)
    sky = sky * (1 - cl) + cl * np.array([1.0, 0.80, 0.78], np.float32)
    M[:] = sky
    # ---- outer sea
    d_out = np.clip((sy - HOR) / (0.36 - HOR), 0, 1)
    so = ramp(d_out, [(0, (0.80, 0.80, 0.90)), (0.25, (0.55, 0.66, 0.90)), (1, (0.20, 0.38, 0.80))])
    # the swell arriving in step with the mole: crests are circles about the quay centre
    k = 2 * np.pi / LAM
    pix = (A_P / (wy + B_P) ** 2) * S * LAM            # wavelength on the canvas, px
    vis = np.clip((pix - 2.0) / 5.0, 0, 1)
    sw = np.cos(k * (rho - R)) * vis
    glit = np.exp(-((sx - 0.22) / 0.16) ** 2)
    spark = (rng.random((S, S)) < 0.16 + 0.34 * glit) * rng.random((S, S))
    hi = np.array([1.0, 0.95, 0.72], np.float32); lo = np.array([0.10, 0.14, 0.52], np.float32)
    tt = (0.5 * sw + 0.55 * spark * (0.4 + glit))[..., None]
    so = np.where(tt > 0, so + (hi - so) * np.clip(tt, 0, 1), so + (lo - so) * np.clip(-tt, 0, 1) * 0.7)
    M[sea_out] = so[sea_out]
    # ---- basin: the real wave field
    ssx, ssy = sources()
    re, im = field(wx.astype(np.float64), wy.astype(np.float64), ssx, ssy, k)
    amp = np.sqrt(re ** 2 + im ** 2)
    a0 = np.percentile(amp[water_in], 96)
    ampn = np.clip(amp / a0, 0, 2.2)
    rip = re / np.maximum(amp, 1e-9)
    d_in = np.clip((sy - 0.33) / (0.80 - 0.33), 0, 1)
    res = np.clip((pix - 2.0) / 6, 0, 1)                      # are single crests resolved on the canvas?
    lvl = np.clip(ampn, 0, 2.2) * (1 + 0.75 * rip * res)      # brightness IS the height of the water
    wat = ramp(lvl, [(0, (0.09, 0.17, 0.55)), (0.35, (0.10, 0.36, 0.72)), (0.75, (0.12, 0.62, 0.74)),
                     (1.15, (0.55, 0.86, 0.76)), (1.6, (1.0, 0.94, 0.66)), (2.2, (1.0, 1.0, 0.96))])
    far = ramp(lvl, [(0, (0.30, 0.42, 0.80)), (0.5, (0.45, 0.62, 0.90)), (1.1, (0.80, 0.88, 0.92)), (1.8, (1.0, 0.95, 0.80))])
    wf = np.clip(1 - d_in * 2.2, 0, 1)[..., None] * 0.7
    wat = wat * (1 - wf) + far * wf
    M[water_in] = wat[water_in]
    # ---- land (painted flat here; houses are drawn on top)
    ln = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (S // 16, S // 16)), 2.0), 16, order=1)[:S, :S]
    ln /= ln.std()
    lc = ramp(np.clip(0.5 + 0.35 * ln, 0, 1), [(0, (0.36, 0.56, 0.30)), (0.5, (0.62, 0.70, 0.34)), (1, (0.86, 0.80, 0.50))])
    M[land] = lc[land]
    # quay apron
    rc = np.sqrt(wx ** 2 + (wy - 1500) ** 2)
    quay = land & (rc < 1548) & (wy < 1500)
    M[quay] = np.array([0.93, 0.86, 0.74], np.float32)

    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8))
    dr = ImageDraw.Draw(img)

    def P(x, y, z=0.0):
        a, b = to_screen(x, y, z)
        return (float(a) * S, float(b) * S)

    def c8(c, f=1.0):
        return tuple(int(max(0, min(1, v * f)) * 255) for v in c)

    # ---- distant islands on the horizon
    for (cx, w, h, col) in [(0.12, 0.16, 0.022, (0.62, 0.62, 0.84)), (0.47, 0.10, 0.012, (0.70, 0.70, 0.88)),
                            (0.80, 0.22, 0.028, (0.56, 0.58, 0.82))]:
        xs_ = np.linspace(cx - w / 2, cx + w / 2, 60)
        prof = h * np.abs(np.sin(np.pi * (xs_ - xs_[0]) / w)) ** 0.7 * (1 + 0.25 * np.sin(xs_ * 90) + 0.15 * np.sin(xs_ * 211))
        pts = [(x * S, (HOR - p) * S) for x, p in zip(xs_, prof)] + [(xs_[-1] * S, HOR * S + 1), (xs_[0] * S, HOR * S + 1)]
        dr.polygon(pts, fill=c8(col))

    atoms_x, atoms_y, atoms_c, atoms_L, atoms_W, atoms_th = [], [], [], [], [], []

    def atom(x, y, col, L, W, th=0.0):
        atoms_x.append(x); atoms_y.append(y); atoms_c.append(col); atoms_L.append(L); atoms_W.append(W); atoms_th.append(th)

    # ---- sailing boats outside
    for (bx, by, sc_, col) in [(-1500, 4200, 1.0, (1.0, 0.96, 0.86)), (-300, 5200, 1.0, (0.98, 0.80, 0.42)),
                               (900, 3900, 1.0, (1.0, 0.97, 0.90)), (1900, 4800, 1.0, (0.95, 0.55, 0.40)),
                               (-2600, 6500, 1.0, (1.0, 0.95, 0.85)), (600, 7500, 1.0, (1.0, 0.9, 0.8)),
                               (2900, 7000, 1.0, (0.98, 0.82, 0.5))]:
        hull_w = 70 * sc_; mast = 150 * sc_
        dr.polygon([P(bx - hull_w / 2, by, 10), P(bx + hull_w / 2, by, 10), P(bx + hull_w * 0.35, by, 0), P(bx - hull_w * 0.4, by, 0)],
                   fill=c8((0.25, 0.2, 0.45)))
        dr.polygon([P(bx - 4, by, 14), P(bx - 4, by, mast), P(bx - hull_w * 0.55, by, 16)], fill=c8(col))
        dr.polygon([P(bx + 4, by, 14), P(bx + 4, by, mast * 0.85), P(bx + hull_w * 0.45, by, 16)], fill=c8(col, 0.9))
        # reflection
        px_, py_ = P(bx, by, 0)
        for j in range(5):
            atom(px_ + rng.normal(0, 3) * S / 4096, py_ + (6 + 7 * j) * S / 4096, col, 22 * S / 4096, 6 * S / 4096)

    # ---- the mole: 128 gates, colour = 2^x mod 21, one colour raised
    WALL = 105.0
    pitch_ang = DEL                      # chord pitch
    for x in range(Q):
        xa, xb = XS[x] - DEL / 2, XS[x] + DEL / 2
        ya, yb = sqrt(R * R - xa * xa), sqrt(R * R - xb * xb)
        # pier masonry
        dr.polygon([P(xa, ya, 0), P(xb, yb, 0), P(xb, yb, WALL), P(xa, ya, WALL)], fill=c8((0.90, 0.84, 0.74)))
        g0, g1 = XS[x] - DEL * 0.36, XS[x] + DEL * 0.36
        h0, h1 = sqrt(R * R - g0 * g0), sqrt(R * R - g1 * g1)
        col = VALCOL[vals[x]]
        if vals[x] == OPEN_VALUE:
            # raised gate: dark opening below, the board hoisted above the parapet
            dr.polygon([P(g0, h0, 0), P(g1, h1, 0), P(g1, h1, WALL * 0.72), P(g0, h0, WALL * 0.72)], fill=c8((0.10, 0.16, 0.40)))
            dr.polygon([P(g0, h0, WALL * 0.80), P(g1, h1, WALL * 0.80), P(g1, h1, WALL * 1.55), P(g0, h0, WALL * 1.55)], fill=c8(col))
        else:
            dr.polygon([P(g0, h0, 2), P(g1, h1, 2), P(g1, h1, WALL * 0.72), P(g0, h0, WALL * 0.72)], fill=c8(col))
    # parapet line + walkway
    for x in range(Q):
        xa, xb = XS[x] - DEL / 2, XS[x] + DEL / 2
        ya, yb = sqrt(R * R - xa * xa), sqrt(R * R - xb * xb)
        dr.polygon([P(xa, ya, WALL), P(xb, yb, WALL), P(xb, yb + 26, WALL), P(xa, ya + 26, WALL)], fill=c8((0.97, 0.92, 0.80)))
    # end lights
    for sgn in (-1, 1):
        ex = sgn * (XS[-1] + DEL * 1.6); ey = sqrt(R * R - ex * ex)
        for j, (z0, z1) in enumerate([(0, 60), (60, 110), (110, 160), (160, 205)]):
            w0 = 26 - 3 * j
            dr.polygon([P(ex - w0, ey, z0), P(ex + w0, ey, z0), P(ex + w0 - 3, ey, z1), P(ex - w0 + 3, ey, z1)],
                       fill=c8((0.90, 0.22, 0.20) if j % 2 else (0.99, 0.96, 0.90)))
        dr.polygon([P(ex - 16, ey, 205), P(ex + 16, ey, 205), P(ex, ey, 250)], fill=c8((0.2, 0.25, 0.55)))

    # ---- town on the round quay (world polar coordinates about the Rowland centre)
    def Wp(rad, t, z=0.0):
        return P(rad * np.sin(t), 1500 - rad * np.cos(t), z)

    walls = [(0.99, 0.93, 0.80), (0.98, 0.80, 0.70), (0.96, 0.86, 0.60), (0.86, 0.90, 0.92), (0.99, 0.96, 0.90), (0.95, 0.72, 0.60)]
    roofs = [(0.92, 0.45, 0.22), (0.88, 0.38, 0.24), (0.96, 0.55, 0.26), (0.80, 0.36, 0.30), (0.45, 0.50, 0.70)]
    houses = []
    for row in range(6):
        rad = 1600 + row * 62
        t = -1.25
        while t < 1.25:
            w = rng.uniform(34, 70) / rad
            if rng.random() < 0.82:
                houses.append((rad, t, w, rng.uniform(22, 44), rng.integers(len(walls)), rng.integers(len(roofs)), rng.random()))
            else:
                # a tree instead
                houses.append((rad, t, w, -1, 0, 0, rng.random()))
            t += w + rng.uniform(4, 16) / rad
    houses.sort(key=lambda h: h[0])           # nearest the water first = farthest from the eye... draw far first
    for (rad, t, w, hgt, wi, ri, u) in houses:
        dep = 34.0
        if hgt < 0:
            cxp, cyp = Wp(rad + 15, t + w / 2, 18)
            rr = 22 * S / 4096 * (1.0 + 0.6 * u)
            px_, py_ = Wp(rad + 15, t + w / 2, 0)
            sc_ = S / 4096 * 2.6
            dr.ellipse([px_ - 22 * sc_, py_ - 48 * sc_, px_ + 22 * sc_, py_ + 4 * sc_], fill=c8((0.16, 0.42, 0.26)))
            dr.ellipse([px_ - 16 * sc_, py_ - 52 * sc_, px_ + 6 * sc_, py_ - 22 * sc_], fill=c8((0.40, 0.62, 0.28)))
            continue
        t0, t1 = t, t + w
        r_far, r_near = rad, rad + dep        # larger radius = further from the water = nearer the eye
        # far roof slope (faces the sea, in light), near slope (faces us), near wall
        rf = roofs[ri]; wl = walls[wi]
        dr.polygon([Wp(r_far, t0, hgt), Wp(r_far, t1, hgt), Wp((r_far + r_near) / 2, t1, hgt + 14), Wp((r_far + r_near) / 2, t0, hgt + 14)],
                   fill=c8(rf, 1.08))
        dr.polygon([Wp(r_near, t0, hgt), Wp(r_near, t1, hgt), Wp((r_far + r_near) / 2, t1, hgt + 14), Wp((r_far + r_near) / 2, t0, hgt + 14)],
                   fill=c8(rf, 0.86))
        dr.polygon([Wp(r_near, t0, 0), Wp(r_near, t1, 0), Wp(r_near, t1, hgt), Wp(r_near, t0, hgt)], fill=c8(wl))
        # windows as single dabs
        nwin = max(1, int(w * rad / 16))
        for j in range(nwin):
            for zz in ([hgt * 0.55] if hgt < 32 else [hgt * 0.35, hgt * 0.72]):
                px_, py_ = Wp(r_near, t0 + (j + 0.5) * w / nwin, zz)
                atom(px_, py_, (0.25, 0.42, 0.72) if rng.random() < 0.8 else (0.30, 0.55, 0.45), 15 * S / 4096, 10 * S / 4096, np.pi / 2)

    for j in range(260):
        ty_ = rng.uniform(1200, 3300); side = rng.choice([-1, 1])
        hx = (1500 + (ty_ - 1500) * 0.32) if ty_ < 2408 else (1790 + (ty_ - 2408) * 1.1)
        tx_ = side * (hx + rng.uniform(30, 500))
        px_, py_ = P(tx_, ty_, 20)
        if 0 <= px_ < S:
            sc_ = S / 4096 * 2.2 * 2500 / (ty_ + B_P)
            dr.ellipse([px_ - 20 * sc_, py_ - 30 * sc_, px_ + 20 * sc_, py_ + 8 * sc_], fill=c8((0.16, 0.42, 0.26) if rng.random() < 0.7 else (0.96, 0.62, 0.30)))
            dr.ellipse([px_ - 15 * sc_, py_ - 32 * sc_, px_ + 4 * sc_, py_ - 10 * sc_], fill=c8((0.42, 0.64, 0.28)))
    # campanile
    for (rad_, t_, hh_) in [(1668, -0.20, 190)]:
        wq = 15 / rad_
        dr.polygon([Wp(rad_, t_ - wq, 0), Wp(rad_, t_ + wq, 0), Wp(rad_, t_ + wq, hh_), Wp(rad_, t_ - wq, hh_)], fill=c8((0.99, 0.95, 0.84)))
        dr.polygon([Wp(rad_, t_ - wq * 1.2, hh_), Wp(rad_, t_ + wq * 1.2, hh_), Wp(rad_, t_, hh_ + 60)], fill=c8((0.90, 0.40, 0.22)))
        for zz in (hh_ * 0.82, hh_ * 0.55):
            px_, py_ = Wp(rad_, t_, zz)
            atom(px_, py_, (0.2, 0.3, 0.6), 18 * S / 4096, 11 * S / 4096, np.pi / 2)
    # ---- bollards: Q to a period, bollard k where sin(beta) = k lam / (Q del)
    kk = np.arange(-118, 119)
    tb = 2 * np.arcsin(kk * LAM / (Q * DEL))
    for kq, t in zip(kk, tb):
        px_, py_ = Wp(1512, t, 0)
        if not (0 <= px_ < S):
            continue
        big = (kq % 8 == 0)
        atom(px_, py_ - (7 if big else 4) * S / 4096, (0.86, 0.22, 0.20) if big else (0.16, 0.18, 0.42),
             (22 if big else 13) * S / 4096, (11 if big else 8) * S / 4096, np.pi / 2)
    # ---- moored boats between the foci, spray at the foci
    foci = [m * Q / order for m in range(-4, 5)]
    for m in range(-5, 5):
        for frac in (0.3, 0.5, 0.7):
            kb = (m + frac) * Q / order
            if abs(kb) > 100:
                continue
            t = 2 * np.arcsin(kb * LAM / (Q * DEL))
            bx, by = (1500 - 26) * np.sin(t), 1500 - (1500 - 26) * np.cos(t)
            col = [(0.92, 0.30, 0.25), (0.98, 0.80, 0.30), (0.98, 0.96, 0.90), (0.25, 0.45, 0.80), (0.30, 0.62, 0.45)][rng.integers(5)]
            dx_, dy_ = np.cos(t), np.sin(t)          # along the quay
            L = 21
            dr.polygon([P(bx - dx_ * L, by - dy_ * L, 0), P(bx - dx_ * L * 0.6 + dy_ * 9, by - dy_ * L * 0.6 - dx_ * 9, 0),
                        P(bx + dx_ * L * 0.7 + dy_ * 9, by + dy_ * L * 0.7 - dx_ * 9, 0), P(bx + dx_ * L, by + dy_ * L, 0),
                        P(bx + dx_ * L * 0.7 - dy_ * 9, by + dy_ * L * 0.7 + dx_ * 9, 0), P(bx - dx_ * L * 0.6 - dy_ * 9, by - dy_ * L * 0.6 + dx_ * 9, 0)],
                       fill=c8(col))
            a = P(bx, by, 0); b = P(bx, by, 60)
            dr.line([a, b], fill=c8((0.35, 0.25, 0.3)), width=max(1, int(4 * S / 4096)))
    spray = []
    for f in foci:
        t = 2 * np.arcsin(f * LAM / (Q * DEL))
        for j in range(46):
            rr = 1500 - abs(rng.normal(0, 16)) - 2; tt_ = t + rng.normal(0, 0.006)
            px_, py_ = P(rr * np.sin(tt_), 1500 - rr * np.cos(tt_), abs(rng.normal(0, 22)))
            atom(px_, py_, (1.0, 1.0, 0.97) if rng.random() < 0.7 else (0.86, 0.93, 1.0), 16 * S / 4096, 12 * S / 4096, rng.uniform(0, 3))

    M = np.asarray(img).astype(np.float32) / 255
    # ---- stroke direction and dab size
    theta = np.zeros((S, S), np.float32)
    theta[sy < HOR] = 0.0
    tn = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (S // 32, S // 32)), 1.5), 32, order=1)[:S, :S]
    theta = np.where(land, tn / tn.std() * 1.2, theta).astype(np.float32)
    scale = np.clip(0.50 + 0.85 * (sy - HOR) / (0.9 - HOR), 0.5, 1.25).astype(np.float32)
    scale[sy < HOR] = 0.8
    molemask = (rho > R - 40) & (rho < R + 260) & below & (np.abs(wx) < 1900)
    scale[molemask] = 0.45
    scale[(rc > 1425) & (rc < 1560) & (wy < 1500) & below] = 0.62
    atoms = dict(x=np.array(atoms_x), y=np.array(atoms_y), col=np.array(atoms_c), L=np.array(atoms_L),
                 W=np.array(atoms_W), th=np.array(atoms_th), jit=0.12, ht=1.3)
    return M, theta, scale, atoms


if __name__ == '__main__':
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
    out = sys.argv[2] if len(sys.argv) > 2 else 'proof_harbour.png'
    M, theta, scale, atoms = build(S)
    Image.fromarray((M * 255).astype(np.uint8)).save('motif_harbour.png')
    bw = int(0.022 * S)
    M2, mask = dabs.seurat_border(M, bw)
    scale[mask] = 0.8
    m = (atoms['x'] > bw) & (atoms['x'] < S - bw) & (atoms['y'] > bw) & (atoms['y'] < S - bw)
    for kx in ('x', 'y', 'col', 'L', 'W', 'th'):
        atoms[kx] = atoms[kx][m]
    im = dabs.paint(M2, theta, scale, size=13.0 * S / 4096, seed=5, atoms=[atoms])
    Image.fromarray(im).save(out)
    print('saved', out)
