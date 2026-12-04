"""triptych.py -- one elliptic curve, three signs (ECC: Weierstrass, Montgomery, Edwards).
  left    y^2 = x^3 - (13/3) x + 92/27          chord-and-reflect: P + Q
  middle  v^2 = u^3 + 4 u^2 + u  (u = x - 4/3)  the same shape moved; only the shadows on the
                                                 axis are kept (x-only arithmetic, X25519)
  right   x^2 + y^2 = 1 + x^2 y^2 / 3           (x, y) = (sqrt6 u/v, (u-1)/(u+1)): a clock
The same P (white), Q (yellow), P+Q (red) are lit in all three."""
import sys
import numpy as np
from scipy.special import ellipj, ellipk, ellipkinc
from neon import *

A = 4.0
f = lambda u: u**3 + A * u * u + u

def madd(P, Q):
    (x1, y1), (x2, y2) = P, Q
    lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam - A - x1 - x2
    return (x3, lam * (x1 - x3) - y1)

P = (0.05, np.sqrt(f(0.05)))
Q = (0.30, np.sqrt(f(0.30)))
S_ = madd(P, Q)
D_ = madd(P, (Q[0], -Q[1]))
d = (A - 2) / (A + 2)

def edw(p):
    u, v = p
    return (np.sqrt(A + 2) * u / v, (u - 1) / (u + 1))

def eadd(p, q):
    (x1, y1), (x2, y2) = p, q
    t = d * x1 * x2 * y1 * y2
    return ((x1 * y2 + y1 * x2) / (1 + t), (y1 * y2 - x1 * x2) / (1 - t))

def etime(p):
    x, y = p
    t0 = ellipkinc(np.arcsin(abs(x)), d) / (4 * ellipk(d))
    return (t0 if y > 0 else 0.5 - t0) if x > 0 else (1 - t0 if y > 0 else 0.5 + t0)

def checks():
    eP, eQ, eS, eD = map(edw, (P, Q, S_, D_))
    s2 = eadd(eP, eQ)
    print("Edwards law on the mapped points:", np.round(s2, 6), "mapped Montgomery sum:", np.round(eS, 6))
    print("times  t(P), t(Q), t(P+Q), t(P)+t(Q):", *(round(etime(p), 6) for p in (eP, eQ, eS)),
          round((etime(eP) + etime(eQ)) % 1, 6))
    # x-only differential addition (Montgomery): u(P+Q) u(P-Q) = ((uP uQ - 1)/(uP - uQ))^2
    lhs = S_[0] * D_[0]; rhs = ((P[0] * Q[0] - 1) / (P[0] - Q[0])) ** 2
    print("u(P+Q)*u(P-Q) =", round(lhs, 6), " ((uP uQ - 1)/(uP - uQ))^2 =", round(rhs, 6))
    assert np.allclose(s2, eS) and abs(lhs - rhs) < 1e-9
    return eP, eQ, eS, eD

def build(size):
    S = Sign(size); u_ = S.u
    eP, eQ, eS, eD = checks()
    cyv = 1040 * u_
    sc = 100 * u_
    def frame(x0, x1, y0, y1, col):
        r = 26 * u_
        S.tube([(x0 + r, y0), (x1 - r, y0), (x1, y0 + r), (x1, y1 - r), (x1 - r, y1), (x0 + r, y1), (x0, y1 - r), (x0, y0 + r), (x0 + r, y0)], col, w=3, core=False)
    pts_c = dict(P="white", Q="yellow", S="red", D="violet")
    # ---- two cubic signs
    for k, (ox, shift, col) in enumerate(((455 * u_, 4 / 3, "cyan"), (1085 * u_, 0.0, "green"))):
        X = lambda u: ox + (u + shift) * sc if k == 0 else ox + (u + 4 / 3) * sc
        Y = lambda v: cyv - v * sc
        frame(X(-4.45), X(2.05), Y(4.6), Y(-4.6), (70, 40, 130))
        # axes (dim)
        S.tube([(X(-4.3), Y(0)), (X(1.95), Y(0))], (40, 60, 150), w=2, core=False)
        x_axis0 = X(-shift) if k == 0 else X(0)
        S.tube([(x_axis0, Y(4.4)), (x_axis0, Y(-4.4))], (40, 60, 150), w=2, core=False)
        uo = np.linspace(-2 - np.sqrt(3), -2 + np.sqrt(3), 400)
        vo = np.sqrt(np.clip(f(uo), 0, None))
        S.tube(list(zip(X(uo), Y(vo))) + list(zip(X(uo[::-1]), Y(-vo[::-1]))) + [(X(uo[0]), Y(0))], col, w=6)
        ub = np.linspace(0, 1.72, 400) ** 2 / 1.72
        vb = np.sqrt(f(ub))
        S.tube(list(zip(X(ub[::-1]), Y(vb[::-1]))) + list(zip(X(ub), Y(-vb))), col, w=6)
        if k == 0:
            # the chord through P and Q, and the reflection
            lam = (Q[1] - P[1]) / (Q[0] - P[0])
            ua, ub_ = -0.35, S_[0] + 0.22
            S.tube([(X(ua), Y(P[1] + lam * (ua - P[0]))), (X(ub_), Y(P[1] + lam * (ub_ - P[0])))], "amber", w=3)
            S.tube([(X(S_[0]), Y(-S_[1])), (X(S_[0]), Y(S_[1]))], "pink", w=3)
            S.bulb(X(S_[0]), Y(-S_[1]), "amber", r=7)
            for nm, p in (("P", P), ("Q", Q), ("S", S_)):
                S.bulb(X(p[0]), Y(p[1]), pts_c[nm], r=10)
        else:
            # only the shadows on the axis
            for nm, p in (("P", P), ("Q", Q), ("S", S_)):
                S.tube([(X(p[0]), Y(p[1])), (X(p[0]), Y(0))], pts_c[nm], w=2, core=False)
                S.bulb(X(p[0]), Y(p[1]), pts_c[nm], r=5)
                S.bulb(X(p[0]), Y(0), pts_c[nm], r=10)
    # ---- the Edwards sign
    ox, R = 1690 * u_, 235 * u_
    X = lambda x: ox + x * R
    Y = lambda y: cyv - y * R
    frame(X(-1.22), X(1.22), cyv - 4.6 * sc, cyv + 4.6 * sc, (70, 40, 130))
    K = ellipk(d)
    tt = np.linspace(0, 4 * K, 600)
    sn, cn, dn, _ = ellipj(tt, d)
    S.tube(list(zip(X(sn), Y(cn / dn))), "pink", w=6)
    for h in range(24):
        sn, cn, dn, _ = ellipj(4 * K * h / 24, d)
        x, y = sn, cn / dn
        S.tube([(X(1.08 * x), Y(1.08 * y)), (X(1.17 * x), Y(1.17 * y))], "blue" if h % 6 else "white", w=3, core=False)
    for nm, p in (("P", eP), ("Q", eQ), ("S", eS)):
        S.tube([(X(0), Y(0)), (X(p[0]), Y(p[1]))], pts_c[nm], w=3)
        S.bulb(X(p[0]), Y(p[1]), pts_c[nm], r=10)
    S.bulb(X(0), Y(1), "mint", r=8)          # the neutral element: twelve o'clock
    S.bulb(X(0), Y(0), "warm", r=6)
    # conduit and a lamp line above
    for xx, name, col in ((422, "WEIERSTRASS", "cyan"), (1052, "MONTGOMERY", "green"), (1690, "EDWARDS", "pink")):
        S.text(xx * u_, 440 * u_, name, col, px=58)
    S.text(1024 * u_, 230 * u_, "ONE CURVE", "amber", px=150, stroke=5)
    return S

if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 2048
    S = build(size)
    render(S, back="wall", horizon=0.80, seed=4, wet=0.7, ambient=0.16).save("one_curve_three_signs.png")
