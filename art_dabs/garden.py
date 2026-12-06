"""Clipped and Unclipped  --  what a lattice signature gives away, painted in dabs.

Five signers, five secret bases B_k of five plane lattices.  Each LEAF is one signature:
the difference e = H(message) - (lattice point the signer answered with).

front row (pots):   round-off signing (GGH / NTRUSign):  v = B round(B^-1 m)
                    -> e is uniform in the parallelepiped of the SECRET basis (Nguyen-Regev 2006).
back row (trees):   the same five keys, Klein / GPV sampling (the idea inside Falcon):
                    -> e is a round Gaussian of width sigma = 0.7 max|b*|, the same for every key.
From left to right the signers have signed 64, 256, 1024, 4096 and 16384 messages.
"""
import sys, json
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
import dabs

KEYS = [np.array([[1.00, 0.15], [-0.20, 1.05]]),
        np.array([[1.10, -0.35], [0.45, 0.95]]),
        np.array([[0.80, 0.60], [-0.75, 0.70]]),
        np.array([[1.15, 0.10], [0.35, 0.90]]),
        np.array([[0.90, -0.10], [-0.55, 1.10]])]          # rows = basis vectors
NS = [64, 256, 1024, 4096, 16384]
SIG_FACTOR = 0.7


def gso(B):
    b1 = B[0]; mu = B[1] @ b1 / (b1 @ b1); b2s = B[1] - mu * b1
    return b1, b2s, mu


def sign_roundoff(B, m):
    x = m @ np.linalg.inv(B)
    v = np.rint(x) @ B
    return m - v


def dgauss(c, s, rng):
    """discrete Gaussian over Z, centre c (array), parameter s (std)."""
    base = np.floor(c)
    ks = np.arange(-12, 14)
    cand = base[:, None] + ks[None, :]
    w = np.exp(-(cand - c[:, None]) ** 2 / (2 * s * s))
    cdf = np.cumsum(w, 1); cdf /= cdf[:, -1:]
    u = rng.random(len(c))
    idx = (u[:, None] > cdf).sum(1)
    return cand[np.arange(len(c)), idx]


def sign_klein(B, m, sigma, rng):
    b1, b2s, mu = gso(B)
    # nearest-plane with randomised rounding, last vector first
    c2 = (m @ b2s) / (b2s @ b2s)
    z2 = dgauss(c2, sigma / np.linalg.norm(b2s), rng)
    r = m - z2[:, None] * B[1]
    c1 = (r @ b1) / (b1 @ b1)
    z1 = dgauss(c1, sigma / np.linalg.norm(b1), rng)
    v = z1[:, None] * B[0] + z2[:, None] * B[1]
    return m - v


def learn_parallelepiped(E, rng, tries=24):
    """Nguyen-Regev: whiten, then find the directions of least fourth moment."""
    G = E.T @ E / len(E) * 3.0                      # ~ B^T B for uniform in P(B)
    Lc = np.linalg.cholesky(np.linalg.inv(G))       # E Lc is uniform in a unit cube (rotated)
    U = E @ Lc
    best = None
    for t in range(tries):
        w = rng.normal(size=2); w /= np.linalg.norm(w)
        for it in range(200):
            p = U @ w
            g = 4 * (p ** 3) @ U / len(U)
            w2 = w - 0.7 * g
            w2 /= np.linalg.norm(w2)
            if np.linalg.norm(w2 - w) < 1e-9:
                break
            w = w2
        val = np.mean((U @ w) ** 4)
        if best is None or val < best[0]:
            best = (val, w)
    w = best[1]
    w_perp = np.array([-w[1], w[0]])
    cand = np.stack([w, w_perp]) @ np.linalg.inv(Lc)
    return cand                                      # rows ~ +-b_i in some order


def angle_err(cand, B):
    errs = []
    for b in B:
        a = [np.degrees(np.arccos(min(1, abs(c @ b) / np.linalg.norm(c) / np.linalg.norm(b)))) for c in cand]
        errs.append(min(a))
    return max(errs)


def samples(seed=11):
    rng = np.random.default_rng(seed)
    out = []
    for B, n in zip(KEYS, NS):
        m = rng.uniform(-40, 40, (n, 2))
        e1 = sign_roundoff(B, m)
        b1, b2s, mu = gso(B)
        sigma = SIG_FACTOR * max(np.linalg.norm(b1), np.linalg.norm(b2s))
        e2 = sign_klein(B, m, sigma, rng)
        # every answer really is a lattice point
        for e in (e1, e2):
            x = (m - e) @ np.linalg.inv(B)
            assert np.abs(x - np.rint(x)).max() < 1e-8
        out.append((e1, e2, sigma))
    return out


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'math':
    rng = np.random.default_rng(1)
    S_ = samples()
    for k, (B, n) in enumerate(zip(KEYS, NS)):
        e1, e2, sigma = S_[k]
        c1 = learn_parallelepiped(e1, rng); c2 = learn_parallelepiped(e2, rng)
        cov = e2.T @ e2 / n
        print(f'key {k+1}  N={n:6d}  round-off: basis directions recovered to {angle_err(c1, B):5.2f} deg'
              f'   Gaussian: "recovered" {angle_err(c2, B):5.2f} deg,  cov/sigma^2 = [{cov[0,0]/sigma**2:.3f} {cov[0,1]/sigma**2:+.3f} {cov[1,1]/sigma**2:.3f}]'
              f'  mean|e| {np.linalg.norm(e1,axis=1).mean():.3f} vs {np.linalg.norm(e2,axis=1).mean():.3f}')
    # how many signatures until 2 degrees?  median over 40 keys' worth of fresh messages
    B = KEYS[2]
    for n in [16, 64, 256, 1024, 4096, 16384, 65536]:
        errs = []
        for t in range(30):
            m = rng.uniform(-40, 40, (n, 2))
            errs.append(angle_err(learn_parallelepiped(sign_roundoff(B, m), rng, tries=8), B))
        print(f'N={n:6d}  median angle error {np.median(errs):6.2f} deg   ( x sqrt(N) = {np.median(errs)*np.sqrt(n):6.1f})')
    sys.exit()


def ramp(t, stops):
    t = np.asarray(t, np.float32)
    out = np.zeros(t.shape + (3,), np.float32)
    ts = [s[0] for s in stops]
    for k in range(3):
        out[..., k] = np.interp(t, ts, [s[1][k] for s in stops])
    return out


def build(S, seed=4):
    rng = np.random.default_rng(seed)
    u = S / 4096.0
    yy, xx = np.mgrid[0:S, 0:S].astype(np.float32)
    sx = xx / S; sy = yy / S
    HOR = 0.50            # sea horizon
    WALL0, WALL1 = 0.630, 0.668
    M = ramp(sy, [(0, (0.50, 0.72, 0.93)), (0.25, (0.72, 0.85, 0.94)), (0.42, (0.98, 0.92, 0.76)), (0.50, (1.0, 0.86, 0.70))])
    warm = np.exp(-(((sx - 0.80) / 0.35) ** 2 + ((sy - 0.42) / 0.25) ** 2))[..., None]
    M = M * (1 - 0.35 * warm) + 0.35 * warm * np.array([1.0, 0.95, 0.62], np.float32)
    cn = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (S // 16, S // 16)), (1.5, 6)), 16, order=1)[:S, :S]; cn /= cn.std()
    cl = (np.clip((cn - 0.7) * 0.9, 0, 1) * (sy < 0.40))[..., None]
    M = M * (1 - cl) + cl * np.array([1.0, 0.86, 0.82], np.float32)
    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)

    def c8(c, f=1.0):
        return tuple(int(max(0, min(1, v * f)) * 255) for v in c)
    # far hills
    for (base, ampl, col, ph) in [(0.455, 0.050, (0.66, 0.66, 0.88), 0.3), (0.478, 0.036, (0.52, 0.56, 0.82), 1.9)]:
        xs_ = np.linspace(0, 1, 200)
        prof = base - ampl * (0.5 + 0.5 * np.sin(xs_ * 5.1 + ph) * np.sin(xs_ * 2.3 + ph * 2) + 0.12 * np.sin(xs_ * 23 + ph))
        dr.polygon([(x * S, p * S) for x, p in zip(xs_, prof)] + [(S, HOR * S), (0, HOR * S)], fill=c8(col))
    M = np.asarray(img).astype(np.float32) / 255
    # sea strip
    sea = (sy >= HOR) & (sy < 0.56)
    sc = ramp((sy - HOR) / 0.06, [(0, (0.62, 0.74, 0.92)), (1, (0.22, 0.42, 0.82))])
    spark = ((rng.random((S, S)) < 0.18) * rng.random((S, S)))[..., None]
    sc = sc + (np.array([1.0, 0.95, 0.75], np.float32) - sc) * spark * 0.8
    M[sea] = sc[sea]
    # meadow behind the wall
    mead = (sy >= 0.56) & (sy < WALL0)
    mn = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (S // 16, S // 16)), (1.0, 5)), 16, order=1)[:S, :S]; mn /= mn.std()
    mc = ramp(np.clip(0.5 + 0.3 * mn + 2.5 * (sy - 0.59), 0, 1), [(0, (0.80, 0.84, 0.42)), (0.5, (0.55, 0.74, 0.34)), (1, (0.34, 0.60, 0.32))])
    M[mead] = mc[mead]
    # wall
    wl = (sy >= WALL0) & (sy < WALL1)
    wc = ramp((sy - WALL0) / (WALL1 - WALL0), [(0, (1.0, 0.95, 0.82)), (0.22, (1.0, 0.94, 0.80)), (0.28, (0.93, 0.80, 0.70)), (1, (0.80, 0.70, 0.78))])
    M[wl] = wc[wl]
    # terrace: warm gravel, lighter toward the wall
    ter = sy >= WALL1
    tn = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (S // 32, S // 32)), 1.5), 32, order=1)[:S, :S]; tn /= tn.std()
    tc = ramp(np.clip((sy - WALL1) / (1 - WALL1) + 0.08 * tn, 0, 1), [(0, (0.99, 0.88, 0.74)), (0.5, (0.97, 0.80, 0.66)), (1, (0.93, 0.70, 0.62))])
    M[ter] = tc[ter]

    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)
    # sails
    for (bx, by, hh, col) in [(0.07, 0.522, 0.020, (1, 0.97, 0.9)), (0.33, 0.512, 0.012, (0.98, 0.8, 0.45)), (0.62, 0.530, 0.026, (1, 0.97, 0.92)),
                              (0.91, 0.515, 0.014, (0.95, 0.55, 0.4))]:
        dr.polygon([(bx * S, by * S), (bx * S, (by - hh) * S), ((bx - hh * 0.5) * S, by * S)], fill=c8(col))
        dr.polygon([((bx + 0.002) * S, by * S), ((bx + 0.002) * S, (by - hh * 0.8) * S), ((bx + hh * 0.4) * S, by * S)], fill=c8(col, 0.9))
        dr.line([((bx - hh * 0.5) * S, (by + 0.002) * S), ((bx + hh * 0.5) * S, (by + 0.002) * S)], fill=c8((0.2, 0.2, 0.45)), width=max(1, int(5 * u)))

    data = samples()
    UNIT = 470 * u
    cxs = [0.485 + (k - 2) * 0.181 for k in range(5)]
    TREE_Y = 0.30; TREE_BASE = 0.615
    POT_Y = 0.775; POT_BASE = 0.945
    leafsets = []
    tree_cols = [((0.99, 0.86, 0.25), (0.80, 0.42, 0.12), (0.45, 0.22, 0.42)),      # gold
                 ((1.00, 0.62, 0.22), (0.86, 0.26, 0.16), (0.45, 0.14, 0.38)),      # orange-red
                 ((0.86, 0.90, 0.30), (0.34, 0.62, 0.26), (0.10, 0.30, 0.42)),      # green
                 ((1.00, 0.72, 0.62), (0.80, 0.30, 0.46), (0.36, 0.16, 0.50)),      # rose-plum
                 ((0.98, 0.92, 0.36), (0.62, 0.72, 0.22), (0.16, 0.38, 0.36))]      # yellow-green
    pot_cols = [((0.86, 0.94, 0.36), (0.26, 0.62, 0.28), (0.08, 0.26, 0.40)),
                ((0.78, 0.92, 0.42), (0.16, 0.58, 0.36), (0.06, 0.22, 0.44)),
                ((0.92, 0.92, 0.34), (0.36, 0.62, 0.22), (0.10, 0.30, 0.34)),
                ((0.74, 0.92, 0.50), (0.12, 0.56, 0.42), (0.08, 0.20, 0.48)),
                ((0.90, 0.95, 0.38), (0.24, 0.62, 0.30), (0.06, 0.26, 0.42))]
    # ---- shadows on meadow and terrace (violet, to the lower right)
    sh = Image.new('L', (S, S), 0); ds = ImageDraw.Draw(sh)
    for k in range(5):
        cx = cxs[k] * S
        dens = min(1.0, 0.25 + NS[k] / 3000.0)
        ds.ellipse([cx - 380 * u + 120 * u, TREE_BASE * S - 46 * u, cx + 520 * u + 120 * u, TREE_BASE * S + 40 * u], fill=int(200 * dens))
        ds.ellipse([cx - 150 * u + 170 * u, POT_BASE * S - 30 * u, cx + 420 * u + 170 * u, POT_BASE * S + 80 * u], fill=int(230 * (0.45 + 0.55 * dens)))
    sh = np.asarray(sh.filter(__import__('PIL.ImageFilter', fromlist=['x']).GaussianBlur(18 * u))).astype(np.float32) / 255
    M = np.asarray(img).astype(np.float32) / 255
    shm = sh * ((sy > 0.56) & ~wl)
    M = M * (1 - 0.55 * shm[..., None]) + 0.55 * shm[..., None] * np.array([0.42, 0.36, 0.72], np.float32)
    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)

    def branch(x0, y0, ang, length, width, depth, col):
        x1 = x0 + np.cos(ang) * length; y1 = y0 - np.sin(ang) * length
        dr.line([(x0, y0), (x1, y1)], fill=c8(col), width=max(1, int(width)))
        if depth > 0:
            for da in (rng.uniform(0.25, 0.6), -rng.uniform(0.25, 0.6)):
                branch(x1, y1, ang + da, length * rng.uniform(0.62, 0.78), width * 0.62, depth - 1, col)

    for k in range(5):
        e1, e2, sigma = data[k]
        cx = cxs[k] * S
        # --- big tree behind the wall
        cy = TREE_Y * S
        trunk = (0.36, 0.26, 0.48)
        dr.polygon([(cx - 26 * u, TREE_BASE * S), (cx + 26 * u, TREE_BASE * S), (cx + 15 * u, cy + 150 * u), (cx - 15 * u, cy + 150 * u)], fill=c8(trunk))
        dr.polygon([(cx - 26 * u, TREE_BASE * S), (cx - 6 * u, TREE_BASE * S), (cx - 4 * u, cy + 150 * u), (cx - 15 * u, cy + 150 * u)], fill=c8((0.80, 0.52, 0.40)))
        for a0 in (np.pi / 2 - 0.55, np.pi / 2, np.pi / 2 + 0.55):
            branch(cx, cy + 170 * u, a0 + rng.normal(0, 0.08), 200 * u, 17 * u, 4, trunk)
        lit, mid, drk = tree_cols[k]
        ex = e2[:, 0] * UNIT; ey = -e2[:, 1] * UNIT
        lam = np.clip(0.5 + 0.5 * (-ex - ey) / (2.0 * sigma * UNIT) + rng.normal(0, 0.22, len(ex)), 0, 1)
        col = ramp(lam, [(0, drk), (0.5, mid), (1, lit)])
        leafsets.append(dict(x=cx + ex, y=cy + ey, col=col, L=18 * u, W=11.5 * u, th=rng.uniform(0, np.pi, len(ex)), jit=0.0, ht=1.2,
                             divide=True, comp=0.08 if NS[k] >= 1024 else 0.0, neigh=0.36 if NS[k] >= 1024 else 0.15, lam=lam))
    for k in range(5):
        e1, e2, sigma = data[k]
        cx = cxs[k] * S
        # --- clipped tree in a pot
        cy = POT_Y * S
        pw = 105 * u
        dr.polygon([(cx - 9 * u, POT_BASE * S - 120 * u), (cx + 9 * u, POT_BASE * S - 120 * u), (cx + 7 * u, cy), (cx - 7 * u, cy)], fill=c8((0.36, 0.26, 0.48)))
        for a0 in (np.pi / 2 - 0.7, np.pi / 2 - 0.25, np.pi / 2 + 0.25, np.pi / 2 + 0.7):
            branch(cx, cy + 90 * u, a0, 120 * u, 9 * u, 2, (0.36, 0.26, 0.48))
        dr.polygon([(cx - pw, POT_BASE * S - 130 * u), (cx + pw, POT_BASE * S - 130 * u), (cx + pw * 0.72, POT_BASE * S), (cx - pw * 0.72, POT_BASE * S)],
                   fill=c8((0.90, 0.46, 0.26)))
        dr.polygon([(cx - pw, POT_BASE * S - 130 * u), (cx - pw * 0.35, POT_BASE * S - 130 * u), (cx - pw * 0.25, POT_BASE * S), (cx - pw * 0.72, POT_BASE * S)],
                   fill=c8((1.0, 0.66, 0.38)))
        dr.polygon([(cx + pw * 0.5, POT_BASE * S - 130 * u), (cx + pw, POT_BASE * S - 130 * u), (cx + pw * 0.72, POT_BASE * S), (cx + pw * 0.36, POT_BASE * S)],
                   fill=c8((0.62, 0.28, 0.36)))
        dr.rectangle([cx - pw * 1.1, POT_BASE * S - 150 * u, cx + pw * 1.1, POT_BASE * S - 120 * u], fill=c8((0.96, 0.56, 0.30)))
        lit, mid, drk = pot_cols[k]
        ex = e1[:, 0] * UNIT; ey = -e1[:, 1] * UNIT
        lam = np.clip(0.5 + 0.5 * (-ex - ey) / (0.75 * UNIT) + rng.normal(0, 0.24, len(ex)), 0, 1)
        col = ramp(lam, [(0, drk), (0.5, mid), (1, lit)])
        leafsets.append(dict(x=cx + ex, y=cy + ey, col=col, L=16 * u, W=10.5 * u, th=rng.uniform(0, np.pi, len(ex)), jit=0.0, ht=1.2,
                             divide=True, comp=0.09 if NS[k] >= 1024 else 0.0, neigh=0.38 if NS[k] >= 1024 else 0.15, lam=lam))
    wx_, wy_ = 0.228 * S, POT_BASE * S + 8 * u
    blue = (0.24, 0.44, 0.80)
    dr.polygon([(wx_ - 60 * u, wy_), (wx_ + 60 * u, wy_), (wx_ + 50 * u, wy_ - 120 * u), (wx_ - 50 * u, wy_ - 120 * u)], fill=c8(blue))
    dr.polygon([(wx_ - 60 * u, wy_), (wx_ - 22 * u, wy_), (wx_ - 18 * u, wy_ - 120 * u), (wx_ - 50 * u, wy_ - 120 * u)], fill=c8((0.55, 0.74, 0.95)))
    dr.line([(wx_ + 50 * u, wy_ - 40 * u), (wx_ + 135 * u, wy_ - 135 * u)], fill=c8(blue), width=int(18 * u))
    dr.ellipse([wx_ + 118 * u, wy_ - 158 * u, wx_ + 160 * u, wy_ - 118 * u], fill=c8((0.16, 0.30, 0.66)))
    dr.arc([wx_ - 100 * u, wy_ - 125 * u, wx_ - 20 * u, wy_ - 15 * u], 90, 270, fill=c8((0.16, 0.30, 0.66)), width=int(13 * u))
    M = np.asarray(img).astype(np.float32) / 255
    theta = np.zeros((S, S), np.float32)
    theta[sy < 0.44] = 0.35
    scale = np.ones((S, S), np.float32)
    scale[(sy > 0.40) & (sy < 0.68)] = 0.6
    # leaves: shadow side first so the lit ones sit on top
    for a in leafsets:
        o = np.argsort(a['lam'] + rng.normal(0, 0.35, len(a['lam'])))
        for kx in ('x', 'y', 'col', 'th'):
            a[kx] = a[kx][o]
    return M, theta, scale, leafsets


if __name__ == '__main__':
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
    out = sys.argv[2] if len(sys.argv) > 2 else 'proof_garden.png'
    M, theta, scale, atoms = build(S)
    bw = int(0.022 * S)
    M2, mask = dabs.seurat_border(M, bw)
    for a in atoms:
        m = (a['x'] > bw + 4) & (a['x'] < S - bw - 4) & (a['y'] > bw + 4) & (a['y'] < S - bw - 4)
        for kx in ('x', 'y', 'col', 'th'):
            a[kx] = a[kx][m]
    im = dabs.paint(M2, theta, scale, size=13.0 * S / 4096, seed=7, atoms=atoms)
    Image.fromarray(im).save(out)
    print('saved', out)
