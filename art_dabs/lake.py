"""Three Lights in a Line  --  the group law of an elliptic curve as a lake at evening, in dabs.

The skyline IS the curve  y^2 = x^3 - 3x + 1  (an island and a headland); the water is the x-axis,
so the reflection of a point is its inverse.  A lantern stands at every point  nG, |n| <= NMAX:
a lantern above the water at nG carries n small lamps on a mast if n > 0 and n lamps hanging below
it if n < 0; its reflection therefore shows the opposite sign, as it must.
Chord rule: any straight string meets the curve in three lanterns whose numbers add up to zero.
"""
import sys
import numpy as np
from mpmath import mp, mpf, sqrt as msqrt
mp.dps = 60
A, B = -3, 1


def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if abs(x1 - x2) < mpf(10) ** -40:
        if abs(y1 + y2) < mpf(10) ** -40:
            return None
        lam = (3 * x1 * x1 + A) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam - x1 - x2
    return (x3, lam * (x1 - x3) - y1)


def multiples(x0, n):
    G = (mpf(x0), msqrt(mpf(x0) ** 3 + A * mpf(x0) + B))
    out = {}; P = None
    for k in range(1, n + 1):
        P = add(P, G); out[k] = (float(P[0]), float(P[1]))
    return out


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'search':
    best = []
    for x0 in np.linspace(-1.85, 0.33, 437):
        M = multiples(x0, 9)
        inside = [k for k in M if -1.9 <= M[k][0] <= 3.15]
        ks = [k for k in range(1, 9) if k in inside]
        if len(ks) < 7: continue
        xs = sorted(M[k][0] for k in ks)
        sep = min(np.diff(xs))
        lab = {k: (k if M[k][1] > 0 else -k) for k in ks}
        tri_up = []; tri_dn = []
        for a in ks:
            for b in ks:
                if b <= a: continue
                c = a + b
                if c in ks:
                    s = (M[a][1] > 0) + (M[b][1] > 0) + (M[c][1] < 0)     # points a, b, -c collinear
                    if s == 3 or s == 0: tri_up.append((a, b, c))
        best.append((len(ks), len(tri_up), sep, x0, ks, tri_up, [lab[k] for k in ks]))
    best.sort(key=lambda t: (t[0], min(t[1], 3), t[2]), reverse=True)
    for b in best[:12]:
        print(b[0], b[1], round(b[2], 3), round(b[3], 4), b[6], b[5])


# ================================================================= the picture
X0G = -0.24
NMAX = 8
YS = 0.5                      # vertical scale (an affine map keeps lines straight)
XL, XR = -2.5, 3.62
WL = 0.525                    # water line, fraction of the height


def ramp(t, stops):
    t = np.asarray(t, np.float32)
    out = np.zeros(t.shape + (3,), np.float32)
    ts = [s[0] for s in stops]
    for k in range(3):
        out[..., k] = np.interp(t, ts, [s[1][k] for s in stops])
    return out


def build(S, seed=6):
    from PIL import Image, ImageDraw, ImageFilter
    from scipy import ndimage as ndi
    import dabs
    rng = np.random.default_rng(seed)
    u = S / 4096.0
    px = S / (XR - XL)
    wl = WL * S

    def scr(x, y):
        return ((x - XL) * px, wl - y * YS * px)
    Mult = multiples(X0G, NMAX)
    lant = {}                                    # signed label -> (x, y>0)
    for k, (x, y) in Mult.items():
        if XL < x < XR:
            lant[k if y > 0 else -k] = (x, abs(y))
    HT = int(wl) + 1
    yy, xx = np.mgrid[0:HT, 0:S].astype(np.float32)
    wx = XL + xx / px; wy = (wl - yy) / (YS * px)
    f = wx ** 3 + A * wx + B
    land = (f > 0) & (wy * wy < f) & (wy > 0)
    ytop = np.sqrt(np.maximum(f, 0))
    isl = land & (wx < 1.0)
    # ---- sky
    t = yy / wl
    sky = ramp(t, [(0, (0.36, 0.48, 0.84)), (0.35, (0.62, 0.62, 0.88)), (0.62, (0.96, 0.70, 0.74)), (0.85, (1.0, 0.78, 0.48)), (1, (1.0, 0.88, 0.50))])
    sunx, suny = scr(0.93, 0.62)
    d2 = ((xx - sunx) ** 2 + ((yy - suny) * 1.6) ** 2) / (S * S)
    glow = np.exp(-d2 / 0.035)[..., None]
    sky = sky + (np.array([1.0, 0.93, 0.60], np.float32) - sky) * glow * 0.75
    cn = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (HT // 16 + 1, S // 16)), (1.3, 7)), 16, order=1)[:HT, :S]; cn /= cn.std()
    cl = (np.clip((cn - 0.75) * 1.0, 0, 1) * (t < 0.78))[..., None]
    cloudc = ramp(t, [(0, (0.78, 0.62, 0.86)), (0.5, (1.0, 0.62, 0.62)), (1, (1.0, 0.80, 0.50))])
    sky = sky * (1 - cl) + cloudc * cl
    sun = ((xx - sunx) ** 2 + (yy - suny) ** 2) < (62 * u) ** 2
    sky[sun] = np.array([1.0, 0.98, 0.80], np.float32)
    M = sky
    # ---- far shore behind (pale violet), so the curve reads as the near skyline
    far = (wy < 0.20 + 0.06 * np.sin(wx * 2.3) + 0.03 * np.sin(wx * 7.1 + 1)) & (wy > 0)
    M[far] = np.array([0.62, 0.54, 0.80], np.float32)
    # ---- land: backlit, warm where it faces the sun
    n1 = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (HT // 12 + 1, S // 12 + 1)), 1.6), 12, order=1)[:HT, :S]; n1 /= n1.std()
    depth = np.clip((ytop - wy) / 1.2, 0, 1)                     # how far below the skyline
    facing = np.where(wx < 1.0, (wx + 0.75) / 1.1, -(wx - 2.2) / 1.2)   # toward the sun = positive
    n2 = ndi.zoom(ndi.gaussian_filter(rng.normal(0, 1, (HT // 40 + 1, S // 40 + 1)), 1.2), 40, order=1)[:HT, :S]; n2 /= n2.std()
    lit = np.clip(0.62 + 0.30 * np.clip(facing, -1, 1) - 0.22 * depth + 0.10 * n1 + 0.13 * n2, 0, 1)
    lc = ramp(lit, [(0, (0.34, 0.30, 0.62)), (0.25, (0.26, 0.44, 0.54)), (0.45, (0.30, 0.58, 0.40)), (0.65, (0.52, 0.70, 0.34)), (0.82, (0.86, 0.78, 0.36)), (1, (1.0, 0.80, 0.50))])
    rim = np.clip(1 - (ytop - wy) / 0.07, 0, 1)[..., None] * 0.7
    lc = lc + (np.array([1.0, 0.70, 0.40], np.float32) - lc) * rim
    M[land] = lc[land]
    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)

    def c8(c, f=1.0):
        return tuple(int(max(0, min(1, v * f)) * 255) for v in c)
    # ---- lanterns
    LAMP = 19 * u; STEP = 52 * u; BIG = 40 * u
    glowimg = np.zeros((HT, S), np.float32)
    small = Image.new('L', (S, HT), 0); dsm = ImageDraw.Draw(small)
    for n, (x, y) in lant.items():
        sx_, sy_ = scr(x, y)
        sgn = 1 if n > 0 else -1
        y_end = sy_ - sgn * (abs(n) * STEP + BIG)
        dr.line([(sx_, sy_), (sx_, y_end)], fill=c8((0.16, 0.10, 0.30) if n > 0 else (0.95, 0.9, 0.8)), width=max(1, int(5 * u)))
        dsm.line([(sx_, sy_), (sx_, y_end)], fill=255, width=int(60 * u))
        for j in range(1, abs(n) + 1):
            ly = sy_ - sgn * (BIG + (j - 0.4) * STEP)
            dr.ellipse([sx_ - LAMP, ly - LAMP, sx_ + LAMP, ly + LAMP], fill=c8((0.96, 0.22, 0.20)))
            dr.ellipse([sx_ - LAMP * 0.45, ly - LAMP * 0.55, sx_ + LAMP * 0.45, ly + LAMP * 0.35], fill=c8((1.0, 0.72, 0.42)))
            if 0 <= int(ly) < HT:
                glowimg[int(ly), int(sx_)] += 0.25
        dr.ellipse([sx_ - BIG, sy_ - BIG, sx_ + BIG, sy_ + BIG], fill=c8((1.0, 0.86, 0.36)))
        dr.ellipse([sx_ - BIG * 0.55, sy_ - BIG * 0.6, sx_ + BIG * 0.55, sy_ + BIG * 0.5], fill=c8((1.0, 0.99, 0.86)))
        dsm.ellipse([sx_ - BIG * 1.6, sy_ - BIG * 1.6, sx_ + BIG * 1.6, sy_ + BIG * 1.6], fill=255)
        glowimg[int(sy_), int(sx_)] += 1.0
    M = np.asarray(img).astype(np.float32) / 255
    gl = ndi.gaussian_filter(glowimg, 55 * u) * (2 * np.pi * (55 * u) ** 2)
    gl = np.clip(gl * 0.55, 0, 0.6)[..., None]
    lm = np.asarray(small) > 0
    Mg = M + (np.array([1.0, 0.80, 0.40], np.float32) - M) * gl
    M = np.where(lm[..., None] & (gl < 0.0), M, Mg)
    # re-draw the lantern cores on top of the glow
    img2 = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img2)
    for n, (x, y) in lant.items():
        sx_, sy_ = scr(x, y); sgn = 1 if n > 0 else -1
        for j in range(1, abs(n) + 1):
            ly = sy_ - sgn * (BIG + (j - 0.4) * STEP)
            dr.ellipse([sx_ - LAMP, ly - LAMP, sx_ + LAMP, ly + LAMP], fill=c8((0.96, 0.20, 0.18)))
            dr.ellipse([sx_ - LAMP * 0.45, ly - LAMP * 0.55, sx_ + LAMP * 0.45, ly + LAMP * 0.35], fill=c8((1.0, 0.74, 0.44)))
        dr.ellipse([sx_ - BIG, sy_ - BIG, sx_ + BIG, sy_ + BIG], fill=c8((1.0, 0.84, 0.30)))
        dr.ellipse([sx_ - BIG * 0.6, sy_ - BIG * 0.65, sx_ + BIG * 0.6, sy_ + BIG * 0.55], fill=c8((1.0, 0.99, 0.88)))
    top = np.asarray(img2).astype(np.float32) / 255
    # ---- the whole canvas: sky and land above, their mirror below
    M = np.zeros((S, S, 3), np.float32)
    M[:HT] = top
    nb = S - HT
    refl = top[::-1][:nb].copy()
    # ripples: shift rows sideways a little, more with distance from the shore line
    rows = np.arange(nb)
    sh = (np.sin(rows / (7.0 * u)) * 7 + rng.normal(0, 6, nb)) * u * (0.6 + rows / nb * 2.2)
    for r in range(nb):
        refl[r] = np.roll(refl[r], int(round(sh[r])), axis=0)
    refl = refl * np.array([0.68, 0.76, 0.88], np.float32) + np.array([0.02, 0.07, 0.13], np.float32)
    dimr = (ndi.gaussian_filter1d(rng.random(nb), 2 * u) > 0.56)[:, None, None]
    refl = np.where(dimr, refl * 0.80 + np.array([0.08, 0.16, 0.30], np.float32) * 0.5, refl)
    M[HT:] = refl
    # ---- strings: three lanterns on a line
    atoms = dict(x=[], y=[], col=[], L=[], W=[], th=[])

    def atom(x, y, col, L_, W_, th):
        atoms['x'].append(x); atoms['y'].append(y); atoms['col'].append(col); atoms['L'].append(L_); atoms['W'].append(W_); atoms['th'].append(th)
        # and its reflection
        atoms['x'].append(x); atoms['y'].append(2 * wl - y); atoms['col'].append(tuple(0.8 * np.array(col) + np.array([0.02, 0.05, 0.10])))
        atoms['L'].append(L_); atoms['W'].append(W_); atoms['th'].append(-th)
    flagc = [(0.95, 0.25, 0.20), (1.0, 1.0, 0.94), (0.16, 0.30, 0.78)]
    triples = [(1, 2, -3), (1, 7, -8), (2, 6, -8)]
    for tr in triples:
        assert sum(tr) == 0
        pts = sorted([scr(*lant[n]) for n in tr])
        (xa, ya), (xb, yb) = pts[0], pts[-1]
        Lg = np.hypot(xb - xa, yb - ya); th = np.arctan2(yb - ya, xb - xa)
        nfl = int(Lg / (30 * u))
        for j in range(nfl + 1):
            s_ = j / nfl
            atom(xa + (xb - xa) * s_, ya + (yb - ya) * s_, flagc[j % 3], 24 * u, 12 * u, th)
    # a sight line: through +2 and +5 down to the water, where it points at the reflection of +7
    sight = []
    for (a, b, c) in [(2, 5, 7)]:
        P1 = scr(*lant[a]); P3 = scr(lant[c][0], -lant[c][1])
        Lg = np.hypot(P3[0] - P1[0], P3[1] - P1[1]); th = np.arctan2(P3[1] - P1[1], P3[0] - P1[0])
        nfl = int(Lg / (46 * u))
        for j in range(1, nfl):
            s_ = j / nfl
            atoms['x'].append(P1[0] + (P3[0] - P1[0]) * s_); atoms['y'].append(P1[1] + (P3[1] - P1[1]) * s_)
            atoms['col'].append((1.0, 0.55, 0.10)); atoms['L'].append(22 * u); atoms['W'].append(11 * u); atoms['th'].append(th)
    for k in atoms:
        atoms[k] = np.array(atoms[k])
    atoms.update(jit=0.05, ht=1.2)
    theta = np.zeros((S, S), np.float32)
    ys_ = np.arange(S, dtype=np.float32)[:, None] / S
    theta[:HT] = np.where(land, 0.9, 0.25)
    scale = np.ones((S, S), np.float32)
    lm2 = ndi.binary_dilation(lm, iterations=int(6 * u) + 1)
    scale[:HT][lm2] = 0.48
    scale[HT:][lm2[::-1][:nb]] = 0.48
    scale[HT:] *= np.linspace(1.0, 1.25, nb)[:, None]
    return M, theta, scale, atoms, lant


if __name__ == '__main__':
    from PIL import Image
    import dabs
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
    out = sys.argv[2] if len(sys.argv) > 2 else 'proof_lake.png'
    M, theta, scale, atoms, lant = build(S)
    print({n: (round(x, 3), round(y, 3)) for n, (x, y) in sorted(lant.items())})
    bw = int(0.022 * S)
    M2, mask = dabs.seurat_border(M, bw)
    m = (atoms['x'] > bw + 4) & (atoms['x'] < S - bw - 4) & (atoms['y'] > bw + 4) & (atoms['y'] < S - bw - 4)
    for kx in ('x', 'y', 'col', 'L', 'W', 'th'):
        atoms[kx] = atoms[kx][m]
    im = dabs.paint(M2, theta, scale, size=13.0 * S / 4096, seed=12, atoms=[atoms], jit_theta=0.3)
    Image.fromarray(im).save(out)
    print('saved', out)
