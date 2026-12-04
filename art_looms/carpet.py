"""carpet.py -- Mythos 5.2, day 1: hand-knotted pile carpet.
A picture is a grid of KNOTS (palette indices). The engine dyes the wool (abrash:
dye lots change along the weft), ties the knots (pile shading), adds a kilim end,
a warp fringe, and lays the carpet on a stone floor with a shadow."""
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, zoom

PAL = np.array([
    (238, 228, 205),  # 0 ivory
    (158, 42, 36),    # 1 madder red
    (104, 24, 30),    # 2 wine
    (212, 132, 116),  # 3 rose
    (26, 36, 76),     # 4 indigo
    (54, 90, 134),    # 5 mid blue
    (132, 168, 190),  # 6 sky
    (220, 166, 62),   # 7 saffron
    (56, 37, 28),     # 8 walnut
    (98, 126, 86),    # 9 sage
    (200, 162, 118),  # 10 camel
    (74, 36, 64),     # 11 aubergine
    (38, 104, 108),   # 12 teal
    (230, 150, 86),   # 13 apricot
    (246, 240, 226),  # 14 white wool
    (20, 18, 22),     # 15 black-brown
], float) / 255.0
IV, RED, WINE, ROSE, IND, BLUE, SKY, SAF, WAL, SAGE, CAM, AUB, TEAL, APR, WHT, BLK = range(16)


def _lots(rng, n, lo=18, hi=140, amp=0.07):
    """dye lots: piecewise-constant along the rows, with soft joins"""
    out = np.zeros(n)
    i = 0
    while i < n:
        L = rng.integers(lo, hi)
        out[i:i + L] = rng.normal(0, amp)
        i += L
    return gaussian_filter(out, 1.2)


def render(knots, s=2, size=None, seed=0, fringe=None, floor=(216, 209, 196),
           pal=PAL, margin=None, abrash=0.06):
    """knots: (h,w) uint8 palette indices. s: pixels per knot. size: canvas px (square)."""
    rng = np.random.default_rng(seed)
    h, w = knots.shape
    ncol = len(pal)
    # --- dye: abrash per colour per row, plus a small hue drift
    lots = np.stack([_lots(rng, h, amp=abrash) for _ in range(ncol)])       # (ncol,h)
    hue = np.stack([_lots(rng, h, amp=abrash * 0.4) for _ in range(ncol)])
    rows = np.arange(h)[:, None]
    L = lots[knots, rows]
    Hh = hue[knots, rows]
    col = pal[knots].astype(np.float32)                                    # (h,w,3)
    col *= (1 + L + rng.normal(0, 0.035, (h, w)))[..., None].astype(np.float32)
    col[..., 0] *= (1 + Hh).astype(np.float32)
    col[..., 2] *= (1 - Hh).astype(np.float32)
    # --- knots: upscale and shade the pile
    img = np.repeat(np.repeat(col, s, 0), s, 1)
    yy, xx = np.mgrid[0:s, 0:s]
    if s == 1:
        tile = np.ones((1, 1))
    else:
        u = (xx + 0.5) / s - 0.5
        v = (yy + 0.5) / s - 0.5
        tile = 1.0 - 0.16 * v - 0.05 * u - 0.10 * (u * u + v * v) * 4 * 0.5
        tile /= tile.mean()
    img *= np.tile(tile, (h, w))[..., None].astype(np.float32)
    H, W = img.shape[:2]
    # rows are never quite straight: fibre noise and a slow sheen of the pile
    img *= (1 + rng.normal(0, 0.03, (H, W)))[..., None].astype(np.float32)
    sheen = zoom(rng.normal(0, 1, (9, 9)), (H / 9, W / 9), order=3)[:H, :W]
    img *= (1 + 0.035 * sheen)[..., None].astype(np.float32)
    # --- lay it on the floor
    if size is None:
        size = max(H, W) + 8 * 40
    fl = fringe if fringe is not None else int(0.022 * size)
    canvas = np.empty((size, size, 3), np.float32)
    fr = np.random.default_rng(seed + 7)
    base = np.array(floor, float) / 255
    lowf = zoom(fr.normal(0, 1, (7, 7)), size / 7, order=3)[:size, :size]
    grain = gaussian_filter(fr.normal(0, 1, (size, size)), 0.8)
    canvas[:] = base
    canvas *= (1 + 0.025 * lowf + 0.03 * grain)[..., None]
    # slab joints
    for k in range(1, 3):
        p = int(size * k / 3 + fr.integers(-20, 20))
        canvas[p - 1:p + 1, :] *= 0.9
    for k in range(1, 4):
        p = int(size * k / 4 + fr.integers(-30, 30))
        canvas[:, p - 1:p + 1] *= 0.92
    y0 = (size - H) // 2
    x0 = (size - W) // 2
    # shadow
    m = np.zeros((size, size), np.float32)
    m[y0:y0 + H, x0:x0 + W] = 1
    sh = gaussian_filter(np.roll(m, (int(size * .004), int(size * .003)), (0, 1)), size * .004)
    canvas *= (1 - 0.42 * sh)[..., None]
    # fringe: warp ends
    nst = W // 3
    for side in (0, 1):
        length = (fl * (0.72 + 0.28 * fr.random(nst))).astype(int)
        lean = gaussian_filter(fr.normal(0, 1, nst), 6) * 14
        for i in range(nst):
            xs = x0 + 3 * i + 1
            Ln = length[i]
            t = np.arange(Ln)
            dx = (lean[i] * (t / fl) ** 1.5 + 1.2 * np.sin(t / 9.0 + i)).astype(int)
            ys = (y0 - 1 - t) if side == 0 else (y0 + H + t)
            c = np.array([0.93, 0.89, 0.79]) * (0.82 + 0.18 * fr.random())
            ok = (ys >= 0) & (ys < size)
            canvas[ys[ok], np.clip(xs + dx[ok], 0, size - 1)] = c
            canvas[ys[ok], np.clip(xs + dx[ok] + 1, 0, size - 1)] = c * 0.8
    canvas[y0:y0 + H, x0:x0 + W] = img
    # selvedge: overcast edge
    canvas[y0:y0 + H, x0 - 2:x0] *= 0.55
    canvas[y0:y0 + H, x0 + W:x0 + W + 2] *= 0.55
    out = np.clip(canvas, 0, 1) ** (1 / 1.0)
    return Image.fromarray((out * 255 + 0.5).astype(np.uint8))


# ---------- helpers for laying out borders on a knot grid ----------
def frame(k, t, c):
    """paint a frame of thickness t (knots) at the edge of array k, return the inner view"""
    k[:t, :] = c; k[-t:, :] = c; k[:, :t] = c; k[:, -t:] = c
    return k[t:-t, t:-t]


def barber(k, t, c1, c2, period=6):
    """a guard stripe of slanted bars"""
    h, w = k.shape
    y, x = np.mgrid[0:h, 0:w]
    edge = (y < t) | (y >= h - t) | (x < t) | (x >= w - t)
    pat = ((x + y) // (period // 2)) % 2
    k[edge] = np.where(pat[edge] == 0, c1, c2)
    return k[t:-t, t:-t]


def kilim_end(k, t, cols):
    """flat-woven striped ends, top and bottom"""
    n = len(cols)
    for i in range(t):
        c = cols[(i * n) // t]
        k[i, :] = c
        k[-1 - i, :] = c
    return k[t:-t, :]


_FONT = None
def text_mask(s):
    """tiny bitmap text -> bool array (for woven inscriptions)"""
    from PIL import ImageFont, ImageDraw
    f = ImageFont.load_default()
    im = Image.new("L", (8 * len(s) + 8, 16), 0)
    ImageDraw.Draw(im).text((1, 1), s, fill=255, font=f)
    a = np.array(im) > 100
    ys, xs = np.where(a)
    return a[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
