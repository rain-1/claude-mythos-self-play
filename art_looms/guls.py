"""guls.py -- one lattice, six bases (lattice cryptography: the trapdoor is a good basis).
The lattice points (centres of the guls) are the same from top to bottom.  In each band the
ground is tiled by the round-off cells of a basis  B_k = G * Fib_k  (unimodular, so the SAME
lattice): nearly square cells at the top, slivers at the bottom.  A gul is the set of all
messages-plus-error around its lattice point; a knot of a gul is ivory if rounding in that
band's basis sends it home, red if it sends it to some other point."""
import numpy as np
from carpet import *

G = np.array([[90.0, -21.0], [15.0, 87.0]])        # columns g1, g2 (knots)
R = 34.0


def fib(k):
    a, b = 1, 0
    for _ in range(k):
        a, b = a + b, a
    # [[F(k+1), F(k)], [F(k), F(k-1)]]
    return np.array([[a, b], [b, a - b]])


def build(F=900, nb=6):
    bh = F // nb
    yy, xx = np.mgrid[0:F, 0:F]
    z = np.stack([xx - F / 2 + 7.3, yy - F / 2 + 11.1], -1).astype(float)   # (F,F,2)
    cg = np.rint(z @ np.linalg.inv(G).T).astype(int)
    home = cg @ G.T
    dx, dy = np.abs(z[..., 0] - home[..., 0]), np.abs(z[..., 1] - home[..., 1])
    oct_ = np.maximum(np.maximum(dx, dy), (dx + dy) / np.sqrt(2))
    k = np.zeros((F, F), np.uint8)
    stats = []
    for b in range(nb):
        U = fib(b)
        B = G @ U
        cb = np.rint(z @ np.linalg.inv(B).T).astype(int)
        back = cb @ U.T                      # the decoded point, in good coordinates
        ok = (back == cg).all(-1)
        par = (cb[..., 0] + cb[..., 1]) % 2
        ground = np.where(par == 0, IND, BLUE)
        # cell edges
        e = np.zeros((F, F), bool)
        for c in (cb[..., 0], cb[..., 1]):
            e[:, :-1] |= c[:, :-1] != c[:, 1:]
            e[:-1, :] |= c[:-1, :] != c[1:, :]
        ground = np.where(e, SKY, ground)
        g = np.where(oct_ < R, np.where(ok, IV, RED), ground)
        g = np.where((oct_ >= R) & (oct_ < R + 2.5), WAL, g)
        g = np.where((oct_ < R) & (oct_ > R - 4) , np.where(ok, SAF, WINE), g)
        g = np.where(oct_ < 4.5, IND, g)
        rows = slice(b * bh, (b + 1) * bh)
        k[rows] = g[rows]
        ing = oct_ < R
        stats.append((U.tolist(), float(ok[ing].mean()),
                      float(np.linalg.norm(B[:, 0]) * np.linalg.norm(B[:, 1]) / abs(np.linalg.det(B)))))
        if b:
            k[b * bh - 2:b * bh + 2] = IV
            k[b * bh - 1:b * bh + 1] = WINE
    return k, stats


def carpet():
    F = 900
    kf, stats = build(F)
    n = F + 2 * 46
    k = np.full((n + 20, n), IV, np.uint8)
    v = kilim_end(k, 10, [IND, IV, RED, IV, IND])
    v = frame(v, 4, WINE)
    v = barber(v, 6, IV, IND)
    v = frame(v, 2, RED)
    v = reciprocal(v, 26, SAF, WINE)
    v = frame(v, 2, IV)
    v = barber(v, 6, IV, RED)
    v[:] = kf
    return k, stats


def reciprocal(k, t, c1, c2, period=12):
    h, w = k.shape
    y, x = np.mgrid[0:h, 0:w]
    dist = np.minimum(np.minimum(y, h - 1 - y), np.minimum(x, w - 1 - x))
    along = np.where((dist == y) | (dist == h - 1 - y), x, y)
    tri = np.abs((along % period) - period / 2) * 2 / period * (t - 4) + 2
    m = dist < t
    k[m] = np.where(dist[m] < tri[m], c1, c2)
    return k[t:-t, t:-t]


if __name__ == "__main__":
    k, stats = carpet()
    for U, f, defect in stats:
        print(U, f"sent home {f:.3f}  orthogonality defect {defect:.1f}")
    print(k.shape)
    im = render(k, s=2, size=2048, seed=9, fringe=40)
    im.save("the_same_guls_in_six_hands.png")
    im.resize((1024, 1024), Image.LANCZOS).save("g_small.png")
    im.crop((300, 1300, 1000, 2000)).save("g_crop.png")
