"""neon.py -- Mythos 5.2, day 1 (second set): neon at night.
A picture is a set of glass tubes (PIL lines in a colour) and bulbs.  The engine makes them
emit: hot core, coloured halo, light spilled on whatever is behind (a brick wall or the night
air), and a reflection in wet ground or water below a horizon."""
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, zoom

COL = dict(red=(255, 40, 60), pink=(255, 60, 170), orange=(255, 120, 20), amber=(255, 185, 40),
           yellow=(250, 240, 70), green=(60, 255, 120), mint=(80, 255, 210), cyan=(40, 220, 255),
           blue=(50, 110, 255), violet=(150, 80, 255), white=(235, 240, 255), warm=(255, 214, 170))


class Sign:
    def __init__(self, size):
        self.n = size
        self.u = size / 2048.0
        self.tubes = Image.new("RGB", (size, size), (0, 0, 0))
        self.core = Image.new("L", (size, size), 0)
        self.dark = Image.new("L", (size, size), 0)       # unlit structure (silhouettes)
        self.dt, self.dc, self.dd = ImageDraw.Draw(self.tubes), ImageDraw.Draw(self.core), ImageDraw.Draw(self.dark)

    def tube(self, pts, col, w=5, core=True):
        c = COL[col] if isinstance(col, str) else tuple(int(v) for v in col)
        w = max(1, int(round(w * self.u)))
        pts = [(float(x), float(y)) for x, y in pts]
        self.dt.line(pts, fill=c, width=w, joint="curve")
        if core and w >= 3:
            self.dc.line(pts, fill=255, width=max(1, w // 3), joint="curve")

    def bulb(self, x, y, col, r=5):
        c = COL[col] if isinstance(col, str) else tuple(int(v) for v in col)
        r = r * self.u
        self.dt.ellipse([x - r, y - r, x + r, y + r], fill=c)
        q = max(0.6, r * 0.5)
        self.dc.ellipse([x - q, y - q, x + q, y + q], fill=255)

    def text(self, cx, cy, s, col, px=70, stroke=3):
        from PIL import ImageFont
        c = COL[col] if isinstance(col, str) else tuple(col)
        f = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", int(px * self.u))
        sw = max(1, int(stroke * self.u))
        self.dt.text((cx, cy), s, font=f, fill=(0, 0, 0), stroke_width=sw, stroke_fill=c, anchor="mm")
        self.dc.text((cx, cy), s, font=f, fill=0, stroke_width=max(1, sw // 3), stroke_fill=170, anchor="mm")
        self.dc.text((cx, cy), s, font=f, fill=0, anchor="mm")

    def strut(self, pts, w=4):
        self.dd.line([(float(x), float(y)) for x, y in pts], fill=255, width=max(1, int(w * self.u)))


def _blur(a, s):
    """gaussian blur of an (h,w,3) float image; large sigmas on a reduced copy"""
    f = 1
    while s / f > 6 and f < 16:
        f *= 2
    if f == 1:
        return gaussian_filter(a, (s, s, 0))
    sm = a[::f, ::f]
    sm = gaussian_filter(sm, (s / f, s / f, 0))
    out = zoom(sm, (f, f, 1), order=1)
    H, W = a.shape[:2]
    if out.shape[0] < H or out.shape[1] < W:
        out = np.pad(out, ((0, max(0, H - out.shape[0])), (0, max(0, W - out.shape[1])), (0, 0)), mode="edge")
    return out[:H, :W]


def bricks(n, u, rng):
    bw, bh = int(96 * u), int(34 * u)
    y, x = np.mgrid[0:n, 0:n]
    row = y // bh
    xs = x + (row % 2) * (bw // 2)
    colm = xs // bw
    m = max(2, int(3 * u))
    mortar = ((y % bh) < m) | ((xs % bw) < m)
    tone = rng.random((n // bh + 2, n // bw + 3))
    t = tone[row, colm]
    alb = np.stack([0.34 + 0.16 * t, 0.17 + 0.07 * t, 0.13 + 0.05 * t], -1)
    alb *= (1 + 0.10 * gaussian_filter(rng.normal(0, 1, (n, n)), 1.0))[..., None]
    alb[mortar] = (0.2, 0.19, 0.18)
    return alb.astype(np.float32)


def render(sign, back="wall", horizon=0.80, seed=0, ambient=0.035, wet=0.55, sky=None, expo=1.5):
    n, u = sign.n, sign.u
    rng = np.random.default_rng(seed)
    E = np.asarray(sign.tubes, np.float32) / 255.0
    E = gaussian_filter(E, (0.7, 0.7, 0)) ** 1.6          # deeper colour at the tube edge
    core = gaussian_filter(np.asarray(sign.core, np.float32) / 255.0, 0.8)
    halo = 0.9 * _blur(E, 3 * u) + 0.55 * _blur(E, 9 * u)
    far = 0.45 * _blur(E, 28 * u) + 0.35 * _blur(E, 80 * u) + 0.25 * _blur(E, 220 * u)
    light = 1.3 * E + halo + 0.5 * far + core[..., None] * np.array([1.0, 0.97, 0.93], np.float32)
    if back == "wall":
        alb = bricks(n, u, rng)
        bg = alb * (ambient + 5.0 * far + 2.5 * _blur(E, 420 * u))
    else:
        yy = np.linspace(0, 1, n, dtype=np.float32)[:, None, None]
        top = np.array(sky[0] if sky else (0.010, 0.014, 0.045), np.float32)
        low = np.array(sky[1] if sky else (0.07, 0.035, 0.10), np.float32)
        t = np.clip(yy / horizon, 0, 1) ** 1.8
        bg = np.broadcast_to(top * (1 - t) + low * t, (n, n, 3)).copy()
        st = rng.random((n, n)) > 1 - 0.00035
        st[int(horizon * n):] = False
        bg += (gaussian_filter(st.astype(np.float32), 0.7 * u) * rng.uniform(1.5, 5))[..., None]
        bg += 0.25 * far
    dark = gaussian_filter(np.asarray(sign.dark, np.float32) / 255.0, 0.6)[..., None]
    img = bg * (1 - 0.86 * dark) + light
    # --- ground / water: mirror the scene about the horizon
    h0 = int(horizon * n)
    if h0 < n:
        gh = n - h0
        src = img[max(0, h0 - gh):h0][::-1]
        if src.shape[0] < gh:
            src = np.pad(src, ((0, gh - src.shape[0]), (0, 0), (0, 0)))
        rip = gaussian_filter(rng.normal(0, 1, (gh, n)), (1.2 * u, 26 * u))
        rip /= rip.std()
        depth = np.linspace(0.3, 1.0, gh)[:, None]
        sh = (rip * 7 * u * depth).astype(int)
        cols = np.clip(np.arange(n)[None, :] + sh, 0, n - 1)
        rows = np.clip(np.arange(gh)[:, None] + (rip * 5 * u * depth).astype(int), 0, gh - 1)
        refl = src[rows, cols]
        refl = gaussian_filter(refl, (10 * u, 1.5 * u, 0))
        fade = np.linspace(1.0, 0.45, gh, dtype=np.float32)[:, None, None]
        grain = (1 + 0.25 * gaussian_filter(rng.normal(0, 1, (gh, n)), 0.8))[..., None]
        base = np.array((0.012, 0.012, 0.018), np.float32) * grain
        img[h0:] = base + wet * refl * fade * (1 + 0.35 * rip[..., None])
        img[h0 - max(1, int(2 * u)):h0] *= 0.35
    out = 1 - np.exp(-expo * np.clip(img, 0, None))
    out = out ** (1 / 1.12)
    return Image.fromarray((np.clip(out, 0, 1) * 255 + 0.5).astype(np.uint8))
