"""Half a Step.  A shadow-play procession that is its own picture under the half-iterate of e^x - 1.

One strip of two dancers (a red one, a blue one) is drawn in Abel coordinates (u, v), u mod 1,
and the screen shows it through   x = alpha^-1(u),  y = v * dx/du.
So the map  F(x, y) = (f(x), f'(x) y),  f o f = e^x - 1  (the tangent map of the half-iterate)
carries every dancer exactly onto the next one, and F o F, which is e^x - 1 itself, carries each
dancer onto the next of her own colour.  Screen: x from 0 (left edge, the fixed point) to XMAX.
"""
import sys
import numpy as np
from scipy import ndimage as ndi
from screen import *
from abel import Flow, alpha
from heads import FACE, arc

SC = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
OUT = sys.argv[2] if len(sys.argv) > 2 else 'procession.png'
W, H = int(4096 * SC), int(2304 * SC)
XMAX = 2.30
GROUND = H - 150 * SC
PXU = W / XMAX                       # screen pixels per unit of x
RS = int(5120 * min(1.0, SC * 1.6))  # strip pixels per unit of u
V0, V1 = -0.12, 1.36                 # strip range in v
rng = np.random.default_rng(4347)


def dancer(hd, u0, cast):
    """One dancer in the strip cell [u0, u0 + 0.5] x [0, 1.25]; local coords a in 0..1, b in 0..2.5 up."""
    def P(pts):
        return [((u0 + 0.5 * a) * RS, (V1 - 0.5 * b) * RS) for a, b in pts]
    k = 0.5 * RS
    seam = 0.017 * k
    skirt, top, sash, crown = ((CRIMSON, SAFFRON, EMERALD, SAFFRON), (ULTRA, TURQ, ROSE, SAFFRON))[cast]
    skin = PARCH
    # control rod, behind everything
    hd.line(P([(0.50, 1.45), (0.50, -0.3)]), (0.20, 0.15, 0.12), 0.022 * k)
    # trailing sashes (they fly back, to the left)
    for dy, col in ((0.0, sash), (-0.16, top)):
        s = [(0.42, 1.30 + dy), (0.26, 1.42 + dy), (0.10, 1.30 + dy), (-0.04, 1.44 + dy), (0.02, 1.22 + dy),
             (0.14, 1.12 + dy), (0.28, 1.22 + dy), (0.42, 1.14 + dy)]
        hd.poly(P(chaikin(s, 3)), col, seam)
    # back leg / front leg (skin), feet on the ground: heel at a = 0.03, toe of the front foot at a = 0.97
    if cast == 0:
        legs = [[(0.40, 0.75), (0.22, 0.40), (0.14, 0.10), (0.03, 0.06), (0.03, 0.0), (0.30, 0.0), (0.24, 0.12), (0.34, 0.42), (0.52, 0.75)],
                [(0.50, 0.75), (0.66, 0.42), (0.72, 0.12), (0.66, 0.0), (0.97, 0.0), (0.90, 0.07), (0.80, 0.10), (0.78, 0.44), (0.64, 0.75)]]
    else:
        legs = [[(0.38, 0.75), (0.20, 0.52), (0.05, 0.36), (0.03, 0.22), (0.10, 0.20), (0.20, 0.30), (0.30, 0.46), (0.50, 0.75)],
                [(0.48, 0.75), (0.62, 0.40), (0.70, 0.12), (0.64, 0.0), (0.97, 0.0), (0.90, 0.07), (0.80, 0.10), (0.76, 0.44), (0.62, 0.75)]]
    for lg in legs:
        hd.poly(P(chaikin(lg, 2)), skin, seam)
    # anklets
    hd.line(P([(0.69, 0.16), (0.81, 0.16)]), SEAM, seam * 0.8)
    # sarong
    sk = [(0.36, 1.26), (0.62, 1.26), (0.70, 0.95), (0.86, 0.52), (0.60, 0.44), (0.40, 0.50), (0.14, 0.44), (0.26, 0.92)]
    hd.poly(P(chaikin(sk, 3)), skirt, seam)
    # pierced rows on the sarong
    for r in range(5):
        b = 0.60 + r * 0.125
        lo = 0.20 + 0.035 * r + (0.5 if r % 2 else 0) * 0.07
        hi = 0.80 - 0.035 * r
        a = lo
        while a < hi:
            hd.disc(*P([(a, b)])[0], (0.016 if r % 2 else 0.024) * k, CLEAR)
            a += 0.07
    # torso
    hd.poly(P(chaikin([(0.38, 1.24), (0.60, 1.24), (0.66, 1.52), (0.70, 1.76), (0.52, 1.82), (0.32, 1.76), (0.36, 1.50)], 3)), top, seam)
    hd.poly(P(chaikin([(0.35, 1.30), (0.63, 1.30), (0.64, 1.20), (0.34, 1.20)], 2)), crown, seam)   # belt
    for i in range(5):
        hd.disc(*P([(0.39 + 0.05 * i, 1.25)])[0], 0.012 * k, CLEAR)
    for i in range(7):                                                                             # necklace
        t = (i - 3) / 3.0
        hd.disc(*P([(0.52 + 0.11 * t, 1.66 - 0.06 * (1 - t * t))])[0], 0.011 * k, CLEAR)
    # arms: thin, bent, long-fingered
    if cast == 0:
        arms = [[(0.66, 1.72), (0.90, 1.92), (0.84, 2.24)], [(0.36, 1.72), (0.16, 1.60), (0.04, 1.80)]]
    else:
        arms = [[(0.66, 1.72), (0.92, 1.56), (1.00, 1.84)], [(0.36, 1.72), (0.20, 1.94), (0.30, 2.22)]]
    for ar in arms:
        hd.line(P(ar), SEAM, 0.062 * k)
        hd.line(P(ar), skin, 0.040 * k)
        (x1, y1), (x2, y2) = ar[1], ar[2]
        d = np.array([x2 - x1, y2 - y1]); d /= np.hypot(*d)
        n = np.array([-d[1], d[0]])
        for sgn in (-1, 0, 1):   # fingers
            tip = (x2 + d[0] * 0.10 + n[0] * 0.05 * sgn, y2 + d[1] * 0.10 + n[1] * 0.05 * sgn)
            hd.line(P([(x2, y2), tip]), SEAM, 0.018 * k)
        hd.disc(*P([ar[1]])[0], 0.016 * k, SEAM)
        hd.disc(*P([(x1 + (x2 - x1) * 0.8, y1 + (y2 - y1) * 0.8)])[0], 0.034 * k, crown, seam * 0.7)
    # neck, head in profile, crown
    hd.poly(P([(0.47, 1.78), (0.57, 1.78), (0.56, 1.92), (0.48, 1.92)]), skin, seam)
    hu = 0.128
    hc = (0.51, 2.07)
    out = arc(-90, -22, 14) + chaikin([arc(-90, -22, 14)[-1]] + FACE + [(0.48, 1.12), (0.16, 0.99)], 2, closed=False)[1:] + arc(98, 270, 30)
    hd.poly(P([(hc[0] + x * hu, hc[1] - y * hu * 1.0) for x, y in out]), skin, seam)
    eye = chaikin([(-0.2, 0.0), (0.0, -0.11), (0.2, 0.0), (0.0, 0.07)], 2)
    hd.poly(P([(hc[0] + (0.62 + x) * hu, hc[1] - (0.14 + y) * hu) for x, y in eye]), SEAM)
    # hair: a dark cap on the back of the skull, then the tall crown with pierced holes
    cap = [(hc[0] + 1.09 * x * hu, hc[1] - 1.09 * y * hu) for x, y in arc(118, 262, 24)]
    hd.poly(P(cap), (0.25, 0.12, 0.10), seam)
    cr = [(0.41, 2.17), (0.62, 2.17), (0.67, 2.27), (0.61, 2.27), (0.64, 2.38), (0.56, 2.35), (0.53, 2.49), (0.48, 2.36), (0.40, 2.40), (0.42, 2.28), (0.36, 2.27)]
    hd.poly(P(cr), crown, seam)
    for a, b in ((0.48, 2.23), (0.56, 2.24), (0.52, 2.33)):
        hd.disc(*P([(a, b)])[0], 0.013 * k, CLEAR)


def strip():
    hs = int((V1 - V0) * RS)
    hd = Hide(RS, hs, 1)
    # draw each dancer three times so that parts leaving the cell wrap round
    for sh in (-1.0, 0.0, 1.0):
        dancer(hd, sh + 0.0, 0)
        dancer(hd, sh + 0.5, 1)
    T = leather(hd.array(), rng, 0.9)
    return T


def main():
    fl = Flow(xmin=2e-4, xmax=60.0)
    c0 = alpha(np.array([1.0]))[0]                 # a red dancer's heel stands at x = 1
    T0 = strip()
    print('strip', T0.shape)
    pyr = [T0]
    while min(pyr[-1].shape[:2]) > 4:
        a = pyr[-1]
        h2, w2 = a.shape[0] // 2 * 2, a.shape[1] // 2 * 2
        pyr.append(a[:h2, :w2].reshape(h2 // 2, 2, w2 // 2, 2, 3).mean(axis=(1, 3)))
    Y, X = np.mgrid[0:H, 0:W].astype(np.float64)
    x = (X[0] + 0.5) / PXU
    u = fl.alpha(x) - c0
    s = 1.0 / fl.dalpha(x)                         # dx/du
    v = (GROUND - Y) / (PXU * s[None, :])
    uu = np.broadcast_to((u % 1.0)[None, :], v.shape)
    lod = np.clip(np.log2(RS / (PXU * s)), 0, len(pyr) - 1.001)
    lodm = np.broadcast_to(lod[None, :], v.shape)
    inside = (v > V0) & (v < V1 - 1e-6)
    out = np.ones((H, W, 3), np.float32)
    for L in range(len(pyr) - 1):
        m = inside & (np.floor(lodm) == L)
        if not m.any():
            continue
        fr = (lodm[m] - L).astype(np.float32)
        res = []
        for lev in (L, L + 1):
            a = pyr[lev]
            hh, ww = a.shape[:2]
            cu = uu[m] * ww - 0.5
            cv = (V1 - v[m]) / (V1 - V0) * hh - 0.5
            res.append(np.stack([ndi.map_coordinates(a[..., k], [cv, cu], order=1, mode='grid-wrap') for k in range(3)], -1))
        out[m] = res[0] * (1 - fr[:, None]) + res[1] * fr[:, None]
    del pyr
    out = blur3(out, 1.0 * SC)
    # the log
    edge = GROUND + 14 * SC + 7 * SC * noise(1, W, 120 * SC, rng)[0][None, :]
    logm = np.clip((Y - edge) / (2.5 * SC), 0, 1).astype(np.float32)
    out *= (1 - (1 - np.array([0.030, 0.016, 0.010], np.float32)) * logm[..., None])
    light = lamp(H, W, 1350 * SC, 1150 * SC, 1500 * SC, 1.15)[..., None] * np.array([1.0, 0.85, 0.58], np.float32) * 1.6
    img = develop(light * out, cloth(H, W, rng), rng, exposure=1.0, glow=0.16)
    img.save(OUT)
    print('saved', OUT)
    hs = fl.inv(c0 + np.arange(-8, 4) / 2.0)
    print('heels at x =', np.round(hs, 4), ' px', np.round(hs * PXU / SC))


if __name__ == '__main__':
    main()
