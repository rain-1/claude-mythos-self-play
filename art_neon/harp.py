"""harp.py -- lattices as they are actually computed: the number-theoretic transform of ML-KEM.
256 wires (the coefficients of a polynomial mod x^256 + 1, mod q = 3329) fall through seven
layers of butterflies.  A butterfly joins wires j and j+len; its colour is its twiddle factor
zeta = 17^brv7(k) mod 3329 (hue = zeta / 3329).  The first layer has ONE colour: zeta = 1729.
At the bottom the wires arrive in 128 pairs: the polynomial modulo x^2 - 17^(2 brv7(i) + 1)."""
import sys, colorsys
import numpy as np
from neon import *

Q, NN = 3329, 256
brv = lambda k: int(f"{k:07b}"[::-1], 2)
ZETA = [pow(17, brv(k), Q) for k in range(128)]

def ntt(f):
    f = list(f); k = 1; ln = 128
    while ln >= 2:
        for st in range(0, NN, 2 * ln):
            z = ZETA[k]; k += 1
            for j in range(st, st + ln):
                t = z * f[j + ln] % Q
                f[j + ln] = (f[j] - t) % Q
                f[j] = (f[j] + t) % Q
        ln //= 2
    return f

def check():
    rng = np.random.default_rng(0)
    a = rng.integers(0, Q, NN); b = rng.integers(0, Q, NN)
    # schoolbook product mod x^256 + 1
    c = np.zeros(2 * NN, dtype=object)
    for i in range(NN):
        c[i:i + NN] += int(a[i]) * b.astype(object)
    c = [(int(c[i]) - int(c[i + NN])) % Q for i in range(NN)]
    A, B, C = ntt(a.tolist()), ntt(b.tolist()), ntt(c)
    ok = True
    for i in range(128):
        g = pow(17, 2 * brv(i) + 1, Q)
        a0, a1, b0, b1 = A[2 * i], A[2 * i + 1], B[2 * i], B[2 * i + 1]
        ok &= C[2 * i] == (a0 * b0 + a1 * b1 * g) % Q and C[2 * i + 1] == (a0 * b1 + a1 * b0) % Q
    return ok

def hue(z, v=1.0):
    r, g, b = colorsys.hsv_to_rgb(z / Q, 0.92, v)
    return (int(255 * r), int(255 * g), int(255 * b))

def build(size):
    S = Sign(size); u = S.u
    x0, x1 = 0.045 * size, 0.955 * size
    X = lambda j: x0 + (x1 - x0) * j / (NN - 1)
    wts = np.array([9, 7, 5.5, 4.5, 3.6, 3, 2.6])
    top, bot = 0.085 * size, 0.80 * size
    ys = top + (bot - top) * np.concatenate([[0], np.cumsum(wts) / wts.sum()])
    k, ln = 1, 128
    for L in range(7):
        ya, yb = ys[L], ys[L + 1]
        for j in range(NN):
            S.tube([(X(j), ya), (X(j), yb)], (26, 34, 70), w=1.1, core=False)
        for st in range(0, NN, 2 * ln):
            c = hue(ZETA[k]); k += 1
            for j in range(st, st + ln):
                S.tube([(X(j + ln), ya), (X(j), yb)], c, w=1.5, core=False)
                S.tube([(X(j), ya), (X(j + ln), yb)], c, w=1.5, core=False)
        ln //= 2
    for L in range(1, 7):
        S.tube([(x0, ys[L]), (x1, ys[L])], (60, 60, 90), w=1.2, core=False)
    for j in range(NN):
        S.bulb(X(j), top, "white", r=2.3)
        g = pow(17, 2 * brv(j // 2) + 1, Q)
        S.bulb(X(j), bot, hue(g), r=2.6)
    for i in range(128):
        g = pow(17, 2 * brv(i) + 1, Q)
        S.tube([(X(2 * i), bot + 9 * u), (X(2 * i + 1), bot + 9 * u)], hue(g), w=2.2, core=False)
    return S

if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else 2048
    print("zeta[1] =", ZETA[1], " 17 has order", next(t for t in range(1, Q) if pow(17, t, Q) == 1),
          " NTT product matches schoolbook:", check())
    S = build(size)
    render(S, back="wall", horizon=0.87, seed=6, wet=0.7, ambient=0.12).save("seven_layers_of_3329.png")
