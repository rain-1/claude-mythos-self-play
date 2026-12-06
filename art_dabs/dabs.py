"""dabs.py -- a divisionist (pointillist) paint engine.

paint(motif, ...) lays several coats of small oriented dabs of nearly pure pigment
over a primed canvas.  Each dab takes the motif colour under its centre and
*divides* it: most dabs keep the local hue pushed toward the pure pigment, some
take a neighbouring hue, a few take the complementary, neutrals become pale warm
and cool tints.  Lightness is matched by adding white, never black.  Dabs carry a
little thickness (impasto) which is lit from the upper left at the end.

Explicit dabs ("atoms": one dab = one mathematical thing) can be laid in a coat
of their own with given positions and colours.
"""
import numpy as np
import numba as nb
from math import cos, sin
from scipy import ndimage as ndi


# ---------------------------------------------------------------- colour
def rgb2hsv(c):
    r, g, b = c[..., 0], c[..., 1], c[..., 2]
    mx = c.max(-1); mn = c.min(-1); d = mx - mn
    h = np.zeros_like(mx)
    m = d > 1e-9
    rc = np.where(m, (mx - r) / np.where(m, d, 1), 0)
    gc = np.where(m, (mx - g) / np.where(m, d, 1), 0)
    bc = np.where(m, (mx - b) / np.where(m, d, 1), 0)
    h = np.where(mx == r, bc - gc, np.where(mx == g, 2 + rc - bc, 4 + gc - rc))
    h = (h / 6.0) % 1.0
    s = np.where(mx > 1e-9, d / np.where(mx > 1e-9, mx, 1), 0)
    return h, s, mx


def hsv2rgb(h, s, v):
    h = (h % 1.0) * 6
    i = np.floor(h).astype(int) % 6
    f = h - np.floor(h)
    p = v * (1 - s); q = v * (1 - s * f); t = v * (1 - s * (1 - f))
    r = np.choose(i, [v, q, p, p, t, v])
    g = np.choose(i, [t, v, v, q, p, p])
    b = np.choose(i, [p, p, t, v, v, q])
    return np.stack([r, g, b], -1)


LUM = np.array([0.30, 0.59, 0.11])


def divide(rgb, rng, sat=1.35, comp=0.09, neigh=0.24, hue_sd=0.025, val_sd=0.06):
    """Divide target colours (n,3) into pigment dabs (n,3)."""
    n = len(rgb)
    h, s, v = rgb2hsv(rgb)
    lum = rgb @ LUM
    u = rng.random(n)
    hh = h + rng.normal(0, hue_sd, n)
    ss = np.clip(s * sat + 0.05 + rng.normal(0, 0.07, n), 0, 1)
    # neighbouring hues
    m2 = (u > comp) & (u < comp + neigh)
    hh = np.where(m2, h + rng.choice([-1, 1], n) * rng.uniform(0.05, 0.13, n), hh)
    # complementary dabs
    mc = u < comp
    hh = np.where(mc, h + 0.5 + rng.normal(0, 0.04, n), hh)
    ss = np.where(mc, rng.uniform(0.35, 0.75, n), ss)
    # neutrals: pale warm and cool tints side by side
    wn = np.clip((0.20 - s) / 0.20, 0, 1)
    tint_h = rng.choice(np.array([0.07, 0.12, 0.58, 0.64, 0.93, 0.76, 0.45]), n,
                        p=[0.2, 0.18, 0.2, 0.14, 0.12, 0.1, 0.06])
    pick = rng.random(n) < wn
    hh = np.where(pick, tint_h, hh)
    ss = np.where(pick, rng.uniform(0.10, 0.38, n) * (0.6 + 0.8 * (1 - v)), ss)
    # darks lean to blue, violet, deep green, crimson
    wd = np.clip((0.38 - v) / 0.3, 0, 1)
    dark_h = rng.choice(np.array([0.66, 0.72, 0.60, 0.40, 0.95]), n, p=[0.3, 0.25, 0.2, 0.13, 0.12])
    pick = rng.random(n) < wd * 0.6
    hh = np.where(pick, dark_h, hh)
    ss = np.where(pick, rng.uniform(0.6, 0.95, n), ss)
    out = hsv2rgb(hh, np.clip(ss, 0, 1), np.ones(n))
    # match lightness: pure pigment darkened a little by its neighbour, or tinted with white
    tgt = np.clip(lum * (1 + rng.normal(0, val_sd, n)), 0.02, 0.98)
    ol = out @ LUM
    k = tgt / ol
    dark = k < 1
    outd = out * np.minimum(k, 1)[:, None]
    t = np.clip((tgt - ol) / np.maximum(1 - ol, 1e-6), 0, 1)
    outl = out + (1 - out) * t[:, None]
    res = np.where(dark[:, None], outd, outl)
    # very dark pigments are never dead: keep some chroma
    return np.clip(res, 0, 1)


# ---------------------------------------------------------------- stamping
@nb.njit(cache=True)
def _stamp(canvas, height, xs, ys, Ls, Ws, ths, cols, hts, phs, opac):
    H, W, _ = canvas.shape
    for i in range(xs.shape[0]):
        cx = xs[i]; cy = ys[i]; a = Ls[i] * 0.5; b = Ws[i] * 0.5
        c = cos(ths[i]); s = sin(ths[i])
        r = int(max(a, b)) + 2
        x0 = max(0, int(cx) - r); x1 = min(W, int(cx) + r + 1)
        y0 = max(0, int(cy) - r); y1 = min(H, int(cy) + r + 1)
        ph = phs[i]
        edge = min(a, b) * 0.5          # soft edge in units of 1-d
        for y in range(y0, y1):
            for x in range(x0, x1):
                dx = x - cx; dy = y - cy
                u = (dx * c + dy * s) / a
                v = (-dx * s + dy * c) / b
                v = v * (1.0 + 0.22 * u)                   # blunt start, narrower tail
                wob = 0.10 * sin(5.0 * u + ph) + 0.06 * sin(9.0 * v + 2.0 * ph)
                d = u * u + v * v + wob
                if d < 1.0:
                    al = (1.0 - d) * edge
                    if al > 1.0:
                        al = 1.0
                    br = 0.5 + 0.5 * sin(v * b * 1.9 + ph * 3.0)   # bristle ridges along the stroke
                    hh = hts[i] * (1.0 - d) ** 0.6 * (0.7 + 0.3 * br) * (0.85 + 0.35 * u)
                    al2 = al * opac
                    tone = 1.0 + 0.05 * (br - 0.5)
                    for k in range(3):
                        canvas[y, x, k] = canvas[y, x, k] * (1 - al2) + cols[i, k] * tone * al2
                    height[y, x] = height[y, x] * (1 - al) + (height[y, x] * 0.25 + hh) * al


def jitter_grid(shape, spacing, rng, scale=None):
    """Jittered grid positions; `scale` (H,W) is the relative dab size: the grid is laid at the
    finest spacing needed and thinned where the dabs are larger."""
    H, W = shape
    smin = 1.0
    if scale is not None:
        smin = max(0.2, float(scale.min()))
    sp = spacing * smin
    ny = int(H / (sp * 0.92)) + 3; nx = int(W / sp) + 3
    gy, gx = np.mgrid[0:ny, 0:nx].astype(np.float32)
    gx = (gx + (gy % 2) * 0.5) * sp + rng.uniform(-0.45, 0.45, gx.shape).astype(np.float32) * sp - sp * 0.5
    gy = gy * sp * 0.92 + rng.uniform(-0.45, 0.45, gy.shape).astype(np.float32) * sp - sp * 0.5
    x = gx.ravel(); y = gy.ravel()
    m = (x >= 0) & (x < W) & (y >= 0) & (y < H)
    x, y = x[m].astype(np.float64), y[m].astype(np.float64)
    if scale is not None:
        sc = scale[y.astype(int), x.astype(int)]
        keep = rng.random(len(x)) < (smin / np.maximum(sc, smin)) ** 2
        x, y = x[keep], y[keep]
    p = rng.permutation(len(x))
    return x[p], y[p]


def ground(shape, rng, tone=(0.93, 0.90, 0.83)):
    H, W = shape
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    weave = 0.5 * np.sin(xx * 2 * np.pi / 3.1) * (0.6 + 0.4 * np.sin(yy * 2 * np.pi / 6.2)) \
        + 0.5 * np.sin(yy * 2 * np.pi / 3.1) * (0.6 + 0.4 * np.sin(xx * 2 * np.pi / 6.2 + 1.0))
    weave = weave + rng.normal(0, 0.35, (H, W)).astype(np.float32)
    weave = ndi.gaussian_filter(weave, 0.6)
    g = np.empty((H, W, 3), np.float32)
    for k in range(3):
        g[..., k] = tone[k] * (1 + 0.035 * weave)
    return g, (weave * 0.10).astype(np.float32)


def sample(img, x, y):
    H, W = img.shape[:2]
    xi = np.clip(x.astype(int), 0, W - 1); yi = np.clip(y.astype(int), 0, H - 1)
    return img[yi, xi]


def paint(motif, theta=None, scale=None, size=13.0, aspect=1.7, coats=3, seed=0,
          under=0.55, sat=1.35, comp=0.09, neigh=0.24, atoms=None, relief=0.5,
          jit_theta=0.35, coverage=1.0, val_sd=0.06, hue_sd=0.025, tone=(0.93, 0.90, 0.83)):
    """motif: float (H,W,3) in 0..1 at the output size.  theta: (H,W) stroke direction (radians).
    scale: (H,W) relative dab size.  atoms: list of dicts with x,y,L,W,th,col (arrays) laid last.
    Returns uint8 image."""
    rng = np.random.default_rng(seed)
    H, W = motif.shape[:2]
    can, hgt = ground((H, W), rng, tone)
    # thin underpainting: the motif scrubbed over the priming
    blur = np.stack([ndi.gaussian_filter(motif[..., k], size * 1.2) for k in range(3)], -1)
    w = under * (0.75 + 0.25 * rng.random((H, W, 1)).astype(np.float32))
    can = (can * (1 - w) + blur * w).astype(np.float32)
    del blur
    if theta is None:
        theta = np.zeros((H, W), np.float32)
    for coat in range(coats):
        f = [1.25, 1.0, 0.9, 0.85][min(coat, 3)]
        sp = size * f * [0.80, 0.86, 1.0, 1.1][min(coat, 3)] / np.sqrt(coverage)
        x, y = jitter_grid((H, W), sp, rng, scale)
        n = len(x)
        tgt = sample(motif, x, y).astype(np.float64)
        col = divide(tgt, rng, sat=sat, comp=comp * (0.6 if coat == 0 else 1.0), neigh=neigh,
                     val_sd=val_sd, hue_sd=hue_sd).astype(np.float32)
        sc = sample(scale, x, y) if scale is not None else np.ones(n)
        L = size * f * sc * rng.uniform(0.85, 1.2, n) * np.sqrt(aspect)
        Wd = size * f * sc * rng.uniform(0.85, 1.15, n) / np.sqrt(aspect)
        th = sample(theta, x, y) + rng.normal(0, jit_theta, n)
        ht = rng.uniform(0.6, 1.0, n)
        _stamp(can, hgt, x, y, L, Wd, th.astype(np.float64), col, ht, rng.uniform(0, 6.28, n), 0.94)
    if atoms is not None:
        for a in atoms:
            n = len(a['x'])
            col = np.asarray(a['col'], np.float32)
            if a.get('divide', False):
                col = divide(col.astype(np.float64), rng, sat=a.get('sat', sat), comp=a.get('comp', 0.0),
                             neigh=a.get('neigh', 0.2)).astype(np.float32)
            L = np.broadcast_to(np.asarray(a['L'], np.float64), (n,)) * rng.uniform(0.9, 1.1, n)
            Wd = np.broadcast_to(np.asarray(a['W'], np.float64), (n,)) * rng.uniform(0.9, 1.1, n)
            th = np.broadcast_to(np.asarray(a.get('th', 0.0), np.float64), (n,)) + rng.normal(0, a.get('jit', 0.3), n)
            _stamp(can, hgt, np.asarray(a['x'], np.float64), np.asarray(a['y'], np.float64), L, Wd, th,
                   col, rng.uniform(0.8, 1.2, n) * a.get('ht', 1.0), rng.uniform(0, 6.28, n), a.get('op', 0.96))
    return finish(can, hgt, relief)


def finish(can, hgt, relief=0.5):
    h = ndi.gaussian_filter(hgt, 0.8)
    gx = ndi.sobel(h, axis=1) / 8; gy = ndi.sobel(h, axis=0) / 8
    sh = 1.0 + relief * np.clip(-(gx + gy) * 2.2, -0.45, 0.5)
    spec = np.clip(-(gx + gy) * 2.2 - 0.22, 0, 1) * 0.25 * relief
    out = can * sh[..., None] + spec[..., None]
    return (np.clip(out, 0, 1) * 255 + 0.5).astype(np.uint8)


def seurat_border(motif, width, rng=None, depth=0.42):
    """Replace the outer `width` px of the motif by a painted border in the complementary of
    what it touches (Seurat painted his own frames)."""
    H, W = motif.shape[:2]
    m = motif.copy()
    inner = motif[width:H - width, width:W - width]
    sm = np.stack([ndi.gaussian_filter(inner[..., k], width * 0.8, mode='nearest') for k in range(3)], -1)
    pad = np.pad(sm, ((width, width), (width, width), (0, 0)), mode='edge')
    h, s, v = rgb2hsv(pad.astype(np.float64))
    comp = hsv2rgb(h + 0.5, np.full_like(s, 0.75), np.full_like(v, 0.62))
    base = np.array([0.16, 0.15, 0.50])
    comp = 0.30 * comp + 0.70 * base
    comp = np.stack([ndi.gaussian_filter(comp[..., k], width * 2.5, mode='nearest') for k in range(3)], -1)
    yy, xx = np.mgrid[0:H, 0:W]
    d = np.minimum(np.minimum(xx, W - 1 - xx), np.minimum(yy, H - 1 - yy))
    mask = d < width
    m[mask] = comp[mask]
    return m, mask
