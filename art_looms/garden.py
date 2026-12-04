"""garden.py -- post-quantum without lattices, as a garden carpet.
Field: the 27 supersingular curves y^2 = x^3 + A x^2 + x over F_419 (CSIDH's toy prime),
pools on a ring in the order of the 3-isogeny walk; the 5-isogenies are three nonagrams,
the 7-isogenies one 27-pointed star.  Red = Alice's steps, indigo = Bob's; taken in either
order they end at the same pool.  Corners: Merkle trees over SHA-256 (hash-based signatures),
one authentication path each.  Inner border: all 4096 words of the binary Golay code, one
per row of knots (code-based cryptography's ancestor): no two rows agree in more than 16."""
import json, hashlib, os, sys
import numpy as np
from carpet import *

HERE = os.path.dirname(os.path.abspath(__file__))
C = json.load(open(os.path.join(HERE, "math", "csidh.json")))
RING, K5, K7 = C["ring"], C["k"]["5"], C["k"]["7"]
NR = len(RING)


def seg(k, a, b, w, c, co=None):
    """thick segment on the knot grid, optional outline colour"""
    (x1, y1), (x2, y2) = a, b
    pad = int(w) + 4
    xa, xb = int(min(x1, x2)) - pad, int(max(x1, x2)) + pad + 1
    ya, yb = int(min(y1, y2)) - pad, int(max(y1, y2)) + pad + 1
    xa, ya = max(xa, 0), max(ya, 0)
    yy, xx = np.mgrid[ya:min(yb, k.shape[0]), xa:min(xb, k.shape[1])]
    dx, dy = x2 - x1, y2 - y1
    t = np.clip(((xx - x1) * dx + (yy - y1) * dy) / (dx * dx + dy * dy), 0, 1)
    dist = np.hypot(xx - x1 - t * dx, yy - y1 - t * dy)
    sub = k[ya:yb, xa:xb]
    if co is not None:
        sub[dist <= w / 2 + 1.2] = co
    sub[dist <= w / 2] = c


def golay_words():
    B = ["110111000101", "101110001011", "011100010111", "111000101101", "110001011011",
         "100010110111", "000101101111", "001011011101", "010110111001", "101101110001",
         "011011100011", "111111111110"]
    Gm = np.array([[int(c) for c in f"{1 << (11 - i):012b}" + B[i]] for i in range(12)], np.uint8)
    msgs = ((np.arange(4096)[:, None] >> np.arange(11, -1, -1)) & 1).astype(np.uint8)
    W = msgs @ Gm % 2
    wt = np.bincount(W.sum(1), minlength=25)
    assert (wt[[0, 8, 12, 16, 24]] == [1, 759, 2576, 759, 1]).all(), wt
    return W


def merkle(depth=4, tag=b"leaf"):
    lv = [[hashlib.sha256(tag + bytes([i])).digest() for i in range(1 << depth)]]
    while len(lv[-1]) > 1:
        a = lv[-1]
        lv.append([hashlib.sha256(a[i] + a[i + 1]).digest() for i in range(0, len(a), 2)])
    return lv          # lv[0] leaves ... lv[depth] root


def tree(k, x0, y0, leaf, tag, flip=False):
    depth = 5
    lv = merkle(depth, tag)
    dyes = [RED, IND, TEAL, SAF, BLUE, ROSE, SAGE, WINE]
    sp, dy = 9, 34
    pos = {}
    for d in range(depth + 1):
        for i in range(1 << (depth - d)):
            x = x0 + sp * ((i + 0.5) * (1 << d))
            y = y0 + (d * dy if flip else (depth - d) * dy)
            pos[d, i] = (x, y)
    for d in range(depth):
        for i in range(1 << (depth - d)):
            xa, ya = pos[d, i]; xb, yb = pos[d + 1, i // 2]
            on = (leaf >> d) == i
            c = RED if on else WAL
            ym = (ya + yb) / 2
            for a, b in (((xa, ya), (xa, ym)), ((xa, ym), (xb, ym)), ((xb, ym), (xb, yb))):
                seg(k, a, b, 2.2 if on else 1.2, c)
    for (d, i), (x, y) in pos.items():
        on = (leaf >> d) == i
        sib = d < depth and ((leaf >> d) ^ 1) == i
        r = 3 + (d >= 3) + (d == depth) * 2
        x, y = int(x), int(y)
        if on or sib:
            k[y - r - 3:y + r + 4, x - r - 3:x + r + 4] = RED if on else SAF
        k[y - r - 1:y + r + 2, x - r - 1:x + r + 2] = WAL
        k[y - r:y + r + 1, x - r:x + r + 1] = dyes[lv[d][i][0] % 8]


def field(F=1000, ground=IV):
    k = np.full((F, F), ground, np.uint8)
    c = F / 2
    Rr = 372
    P = [(c + Rr * np.sin(2 * np.pi * i / NR), c - Rr * np.cos(2 * np.pi * i / NR)) for i in range(NR)]
    # faint garden beds: concentric rings of the ground
    yy, xx = np.mgrid[0:F, 0:F]
    rr = np.hypot(xx - c, yy - c)
    k[(rr < Rr + 60)] = CAM
    k[(rr < Rr + 56)] = IV
    # 7-isogenies, 5-isogenies, 3-isogenies
    for i in range(NR):
        seg(k, P[i], P[(i + K7) % NR], 3, ROSE, WAL)
    for i in range(NR):
        seg(k, P[i], P[(i + K5) % NR], 3, SAF, WAL)
    for i in range(NR):
        seg(k, P[i], P[(i + 1) % NR], 4, TEAL, WAL)
    # the key exchange: Alice = (3:1, 5:1, 7:2), Bob = (3:2, 5:1, 7:0)
    alice = [K5, K7, K7, 1]
    bob = [1, K5, 1]
    def walk(start, steps, col):
        at = start
        for st in steps:
            seg(k, P[at], P[(at + st) % NR], 7, col, WHT)
            at = (at + st) % NR
        return at
    a_end = walk(0, alice, RED)
    b_end = walk(0, bob, IND)
    s1 = walk(b_end, alice, RED)
    s2 = walk(a_end, bob, IND)
    assert s1 == s2
    # pools
    for i, (x, y) in enumerate(P):
        dx, dy = np.abs(xx - x), np.abs(yy - y)
        o = np.maximum(np.maximum(dx, dy), (dx + dy) / np.sqrt(2))
        big = i in (0, s1)
        r = 27 if big else 23
        k[o < r + 3] = WAL
        k[o < r] = {0: WHT, a_end: ROSE, b_end: SKY, s1: SAF}.get(i, IV)
        if big:
            k[(o < r) & (o > r - 4)] = RED if i == s1 else WAL
        k[(o < r - 5) & (o > r - 7)] = TEAL
        tm = text_mask(str(RING[i]))
        th, tw = tm.shape
        y0, x0 = int(y - th / 2), int(x - tw / 2)
        sub = k[y0:y0 + th, x0:x0 + tw]
        sub[tm] = BLK
    # corners: Merkle trees
    w = 32 * 9
    m = 22
    tree(k, m, m, 11, b"NW", flip=True)
    tree(k, F - m - w, m, 22, b"NE", flip=True)
    tree(k, m, F - m - 5 * 34, 5, b"SW")
    tree(k, F - m - w, F - m - 5 * 34, 28, b"SE")
    return k, dict(alice=RING[a_end], bob=RING[b_end], shared=RING[s1])


def diamonds(k, t, c_bg, cols, period=30):
    h, w = k.shape
    y, x = np.mgrid[0:h, 0:w]
    dist = np.minimum(np.minimum(y, h - 1 - y), np.minimum(x, w - 1 - x))
    along = np.where((dist == y) | (dist == h - 1 - y), x, y)
    m = dist < t
    u = np.abs(along % period - period / 2) + np.abs(dist - t / 2)
    idx = (along // period) % len(cols)
    v = np.full(k.shape, c_bg, np.uint8)
    for r_, col in ((period / 2 - 1, WAL), (period / 2 - 3, None), (period / 4, IV), (period / 8, WAL)):
        v = np.where(u < r_, np.array(cols)[idx] if col is None else col, v)
    k[m] = v[m]
    return k[t:-t, t:-t]


def build():
    F = 994
    kf, info = field(F)
    W = golay_words()
    n_g = F + 2 * 27                      # Golay ring outer size = 1054 -> strips of 1024+...
    b_out = 3 + 8 + 3 + 60 + 3 + 8 + 4
    n = n_g + 2 * b_out
    k = np.full((n + 24, n), IV, np.uint8)
    v = kilim_end(k, 12, [TEAL, IV, RED, IV, SAF, TEAL])
    v = frame(v, 4, WINE)
    v = barber(v, 8, IV, TEAL)
    v = frame(v, 3, IV)
    v = diamonds(v, 60, IND, [RED, SAF, TEAL, ROSE])
    v = frame(v, 3, IV)
    v = barber(v, 8, IV, RED)
    v = frame(v, 3, WAL)
    assert v.shape[0] == n_g, (v.shape, n_g)
    # Golay ring: pinwheel of four strips, 24 knots wide, 1024 long; rows 0..4095 around
    assert n_g - 24 == 1024
    Ln = n_g - 24
    bits = np.where(W == 1, IND, IV).astype(np.uint8)          # (4096, 24), message half first
    idx = (np.arange(4 * Ln) * 4096) // (4 * Ln)               # 4120 rows of knots, 4096 words
    strip = bits[idx]
    # message bits on the inside of the ring
    v[:24, :Ln] = strip[:Ln, ::-1].T                            # top: outside is row 0
    v[:Ln, -24:] = strip[Ln:2 * Ln, :]                          # right: outside is the last column
    v[-24:, 24:] = strip[2 * Ln:3 * Ln, :].T[:, ::-1]
    v[24:, :24] = strip[3 * Ln:, ::-1][::-1, :]
    v = v[24:-24, 24:-24]
    v = frame(v, 3, WAL)
    v[:] = kf
    return k, info


if __name__ == "__main__":
    s = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    k, info = build()
    print(k.shape, info)
    if s == 1:
        im = render(k, s=1, size=k.shape[0] + 110, seed=11, fringe=30)
        im.save("garden_proof.png")
        im.resize((1024, 1024), Image.LANCZOS).save("gd_small.png")
        im.crop((90, 90, 790, 790)).save("gd_crop.png")
    else:
        render(k, s=3, size=4096, seed=11).save("three_gardens_no_lattice_grows_in.png")
