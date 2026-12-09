"""Night-lantern engine: linear-light float canvas, paper-lantern stamps, bloom, tone map.
Painter's order: call stamps far to near.  All colours are linear RGB emission."""
import numpy as np
from scipy.ndimage import gaussian_filter, zoom
from PIL import Image

class Night:
    def __init__(s, W, H, seed=0):
        s.W, s.H = W, H
        s.img = np.zeros((H, W, 3), np.float32)      # opaque scene (bodies)
        s.glow = np.zeros((H, W, 3), np.float32)     # light that should bloom
        s.rng = np.random.default_rng(seed)
        s._cache = {}

    # ---- stamps -------------------------------------------------------
    def _body(s, r, kind):
        key = (round(r * 2) / 2, kind)
        if key in s._cache: return s._cache[key]
        r = key[0]
        asp = {'round': 1.0, 'tall': 1.45, 'box': 1.25}[kind]
        hw, hh = int(np.ceil(r)) + 2, int(np.ceil(r * asp)) + 2
        y, x = np.mgrid[-hh:hh + 1, -hw:hw + 1].astype(np.float32)
        u, v = x / r, y / (r * asp)
        if kind == 'box':
            d = np.maximum(np.abs(u), np.abs(v))
        else:
            d = np.sqrt(u * u + v * v)
        a = np.clip((1 - d) * r * 0.9 + 0.5, 0, 1)                    # coverage
        lum = 0.50 + 0.50 * np.clip(1 - d * d, 0, 1) ** 0.6           # limb darkening of paper
        core = np.exp(-((u) ** 2 + (v - 0.25) ** 2) / 0.10)           # candle low in the body
        if r > 5:
            nr = 6 if kind != 'box' else 3
            ribs = 1 - 0.16 * (np.abs(((v * 0.5 + 0.5) * nr) % 1 - 0.5) < 0.5 * min(0.5, 2.2 / (2 * r * asp / nr)))
            lum = lum * ribs
            cap = (np.abs(v) > 0.86) & (np.abs(u) < 0.55)
            lum = np.where(cap, 0.05, lum)
        s._cache[key] = (a.astype(np.float32), lum.astype(np.float32), core.astype(np.float32), hw, hh)
        return s._cache[key]

    def lantern(s, x, y, r, col, kind='round', bright=1.0, halo=1.0, lit=True):
        """Opaque paper lantern centred (x,y), half-width r px."""
        col = np.asarray(col, np.float32)
        if r < 1.2:                                   # far: a point of light
            s.dot(x, y, col * bright * (r / 1.2) ** 2 * 1.6, max(r, 0.7)); return
        a, lum, core, hw, hh = s._body(r, kind)
        xi, yi = int(round(x)), int(round(y))
        x0, x1, y0, y1 = xi - hw, xi + hw + 1, yi - hh, yi + hh + 1
        cx0, cy0 = max(x0, 0), max(y0, 0); cx1, cy1 = min(x1, s.W), min(y1, s.H)
        if cx0 >= cx1 or cy0 >= cy1: return
        sl = (slice(cy0 - y0, cy1 - y0), slice(cx0 - x0, cx1 - x0))
        A = a[sl][..., None]
        if lit:
            white = np.array([1.0, 0.86, 0.6], np.float32)
            body = (lum[sl][..., None] * col + core[sl][..., None] * white * 0.9) * bright
        else:
            body = lum[sl][..., None] * col * 0.035
        dst = s.img[cy0:cy1, cx0:cx1]
        dst[:] = dst * (1 - A) + body * A
        g = s.glow[cy0:cy1, cx0:cx1]
        g[:] = g * (1 - A) + (body * halo if lit else 0) * A

    def dot(s, x, y, col, sig=0.8, glow=True):
        R = int(np.ceil(sig * 3)) + 1
        xi, yi = int(round(x)), int(round(y))
        if xi < -R or yi < -R or xi >= s.W + R or yi >= s.H + R: return
        yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
        k = np.exp(-((xx - (x - xi)) ** 2 + (yy - (y - yi)) ** 2) / (2 * sig * sig)).astype(np.float32)
        x0, y0 = xi - R, yi - R
        cx0, cy0 = max(x0, 0), max(y0, 0); cx1, cy1 = min(x0 + 2 * R + 1, s.W), min(y0 + 2 * R + 1, s.H)
        if cx0 >= cx1 or cy0 >= cy1: return
        kk = k[cy0 - y0:cy1 - y0, cx0 - x0:cx1 - x0][..., None] * np.asarray(col, np.float32)
        s.img[cy0:cy1, cx0:cx1] += kk
        if glow: s.glow[cy0:cy1, cx0:cx1] += kk

    def add_layer(s, rgb, glow=0.0):
        s.img += rgb
        if glow: s.glow += rgb * glow

    def over(s, rgb, alpha):
        """alpha-over an opaque (dark) layer, e.g. silhouettes; kills glow behind it."""
        a = alpha[..., None]
        s.img = s.img * (1 - a) + rgb * a
        s.glow = s.glow * (1 - a)

    # ---- finishing ----------------------------------------------------
    def bloom(s, sig=(3, 10, 32, 110), w=(0.5, 0.30, 0.16, 0.10)):
        out = np.zeros_like(s.glow)
        for sg, wt in zip(sig, w):
            f = 1 if sg < 6 else (4 if sg < 40 else 16)
            g = s.glow[::f, ::f] if f == 1 else s.glow.reshape(s.H // f, f, s.W // f, f, 3).mean((1, 3))
            b = np.stack([gaussian_filter(g[..., c], sg / f) for c in range(3)], -1)
            if f > 1:
                b = np.stack([zoom(b[..., c], f, order=1) for c in range(3)], -1)[:s.H, :s.W]
            out += wt * b
        return out

    def develop(s, exposure=1.0, bloom_gain=1.0, grain=0.012, gamma=2.2, bloom_kw={}):
        lin = s.img + bloom_gain * s.bloom(**bloom_kw)
        v = 1 - np.exp(-exposure * lin)
        v = np.clip(v, 0, 1) ** (1 / gamma)
        if grain:
            v += s.rng.normal(0, grain, v.shape[:2])[..., None].astype(np.float32) * (0.4 + 0.6 * (1 - v))
        return Image.fromarray((np.clip(v, 0, 1) * 255 + 0.5).astype(np.uint8))

def srgb(h):
    h = h.lstrip('#'); c = np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], np.float32) / 255
    return c ** 2.2

def fbm(shape, rng, octaves=5, base=4):
    H, W = shape; out = np.zeros(shape, np.float32); amp = 1.0
    for o in range(octaves):
        n = base * 2 ** o
        g = rng.normal(size=(n + 2, int(n * W / H) + 2)).astype(np.float32)
        z = zoom(g, (H / n, H / n), order=3)[:H, :W]
        if z.shape != (H, W):
            z = np.pad(z, ((0, H - z.shape[0]), (0, W - z.shape[1])), mode='edge')
        out += amp * z; amp *= 0.5
    return out / np.abs(out).max()

# ---- silhouettes ------------------------------------------------------
from PIL import ImageDraw
POSES = {  # joints in figure units (height ~ 1 standing), y up, x forward (facing +x)
    'crouch': dict(head=(0.33, 0.50), neck=(0.27, 0.43), hip=(-0.02, 0.20), knee=(0.20, 0.27), foot=(0.10, 0.0),
                   knee2=(0.12, 0.06), foot2=(-0.12, 0.0), elbow=(0.36, 0.26), hand=(0.52, 0.13)),
    'stand': dict(head=(0.0, 0.93), neck=(0.0, 0.83), hip=(0.0, 0.50), knee=(0.03, 0.26), foot=(0.02, 0.0),
                  knee2=(-0.04, 0.26), foot2=(-0.06, 0.0), elbow=(0.05, 0.64), hand=(0.08, 0.48)),
    'reach': dict(head=(0.03, 0.93), neck=(0.0, 0.83), hip=(-0.02, 0.50), knee=(0.05, 0.26), foot=(0.08, 0.0),
                  knee2=(-0.06, 0.25), foot2=(-0.12, 0.0), elbow=(0.16, 0.95), hand=(0.24, 1.14)),
    'point': dict(head=(0.0, 0.93), neck=(0.0, 0.83), hip=(0.0, 0.50), knee=(0.03, 0.26), foot=(0.02, 0.0),
                  knee2=(-0.04, 0.26), foot2=(-0.06, 0.0), elbow=(0.14, 0.86), hand=(0.30, 0.98)),
    'child': dict(head=(0.0, 0.90), neck=(0.0, 0.76), hip=(0.0, 0.46), knee=(0.03, 0.24), foot=(0.02, 0.0),
                  knee2=(-0.04, 0.24), foot2=(-0.07, 0.0), elbow=(0.10, 0.80), hand=(0.16, 1.00)),
}
def figure_mask(W, H, x0, y0, h, pose='stand', flip=False, coat=True, head=1.0):
    """White-on-black mask (float HxW) of a capsule figure with feet at (x0,y0), height h px."""
    P = POSES[pose]; sg = -1 if flip else 1
    im = Image.new('L', (W, H), 0); d = ImageDraw.Draw(im)
    J = {k: (x0 + sg * v[0] * h, y0 - v[1] * h) for k, v in P.items()}
    def cap(a, b, w):
        d.line([J[a], J[b]], fill=255, width=max(1, int(w * h)))
        for k in (a, b):
            r = w * h / 2; d.ellipse([J[k][0] - r, J[k][1] - r, J[k][0] + r, J[k][1] + r], fill=255)
    cap('neck', 'hip', 0.135); cap('hip', 'knee', 0.11); cap('knee', 'foot', 0.085)
    cap('hip', 'knee2', 0.11); cap('knee2', 'foot2', 0.085)
    cap('neck', 'elbow', 0.07); cap('elbow', 'hand', 0.06)
    if coat:   # a coat hem widens the torso towards the hip
        nx, ny = J['neck']; hx, hy = J['hip']
        ax, ay = hx - nx, hy - ny; L = (ax * ax + ay * ay) ** 0.5 + 1e-6; px, py = -ay / L, ax / L
        a, b = 0.068 * h, 0.105 * h
        d.polygon([(nx + px * a, ny + py * a), (nx - px * a, ny - py * a),
                   (hx + ax * 0.25 - px * b, hy + ay * 0.25 - py * b), (hx + ax * 0.25 + px * b, hy + ay * 0.25 + py * b)], fill=255)
    r = 0.068 * h * head; d.ellipse([J['head'][0] - r, J['head'][1] - r * 1.1, J['head'][0] + r, J['head'][1] + r * 1.1], fill=255)
    return np.asarray(im, np.float32) / 255, J

def rim_light(mask, lx, ly, col, radius, S=1.0, strength=1.0):
    """Light on a silhouette from a lamp at (lx,ly): rim on the side facing the lamp."""
    H, W = mask.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    dx, dy = lx - xx, ly - yy; d = np.sqrt(dx * dx + dy * dy) + 1e-3
    gy, gx = np.gradient(gaussian_filter(mask, 3.0 * S))
    facing = np.clip(-(gx * dx + gy * dy) / d * 6 * S, 0, 1)        # outward normal . light dir
    fall = 1 / (1 + (d / radius) ** 2)
    return (mask * facing * fall * strength)[..., None] * np.asarray(col, np.float32)
