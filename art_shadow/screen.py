"""Shadow theatre: dyed, pierced hide puppets pressed against a lamp-lit cotton screen.

A picture is   light(x) * product over layers of blur(T_layer)(x) * cloth(x)
where T is an RGB *transmission* image (1 = nothing there, a dye colour = thin dyed hide,
near 0 = seam / thick hide / rod) and the blur grows with the layer's distance from the cloth.
"""
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

# dyes (transmission of thin dyed hide)
CRIMSON = (0.90, 0.14, 0.17)
SAFFRON = (1.00, 0.74, 0.14)
EMERALD = (0.12, 0.66, 0.40)
ULTRA = (0.20, 0.36, 0.86)
VIOLET = (0.60, 0.27, 0.76)
TURQ = (0.12, 0.72, 0.78)
ROSE = (0.98, 0.48, 0.62)
ORANGE = (1.00, 0.50, 0.14)
LEAF = (0.55, 0.78, 0.20)
PARCH = (0.97, 0.86, 0.66)
SEAM = (0.07, 0.045, 0.05)
CLEAR = (1.0, 1.0, 1.0)


def c8(c):
    return tuple(int(round(255 * max(0.0, min(1.0, v)))) for v in c)


def noise(h, w, sigma, rng):
    """Smooth unit-variance noise; big sigmas are made small and zoomed."""
    f = max(1, int(sigma // 3))
    hh, ww = h // f + 3, w // f + 3
    n = ndi.gaussian_filter(rng.standard_normal((hh, ww)).astype(np.float32), sigma / f, mode='wrap')
    n /= n.std() + 1e-9
    if f > 1:
        n = ndi.zoom(n, f, order=1)
    return n[:h, :w]


class Hide:
    """A sheet of puppets drawn with PIL at ss x and box-filtered down."""

    def __init__(self, W, H, ss=2):
        self.W, self.H, self.ss = W, H, ss
        self.im = Image.new('RGB', (W * ss, H * ss), (255, 255, 255))
        self.d = ImageDraw.Draw(self.im)

    def _p(self, pts):
        s = self.ss
        return [(x * s, y * s) for x, y in pts]

    def poly(self, pts, fill, seam=0.0, seam_col=SEAM):
        self.d.polygon(self._p(pts), fill=c8(fill))
        if seam > 0:
            q = self._p(list(pts) + [pts[0], pts[1]])
            self.d.line(q, fill=c8(seam_col), width=max(1, int(round(seam * self.ss))), joint='curve')

    def line(self, pts, col, width):
        self.d.line(self._p(pts), fill=c8(col), width=max(1, int(round(width * self.ss))), joint='curve')
        r = width * self.ss / 2
        for x, y in (self._p(pts)[0], self._p(pts)[-1]):
            self.d.ellipse([x - r, y - r, x + r, y + r], fill=c8(col))

    def disc(self, x, y, r, fill, seam=0.0, seam_col=SEAM):
        self.ellipse(x, y, r, r, fill, seam, seam_col)

    def ellipse(self, x, y, rx, ry, fill, seam=0.0, seam_col=SEAM):
        s = self.ss
        box = [(x - rx) * s, (y - ry) * s, (x + rx) * s, (y + ry) * s]
        if seam > 0:
            self.d.ellipse(box, fill=c8(fill), outline=c8(seam_col), width=max(1, int(round(seam * s))))
        else:
            self.d.ellipse(box, fill=c8(fill))

    def array(self):
        a = np.asarray(self.im, dtype=np.float32) / 255.0
        s = self.ss
        if s > 1:
            a = a.reshape(self.H, s, self.W, s, 3).mean(axis=(1, 3))
        return a


def leather(T, rng, strength=1.0, density=1.6):
    """Hide is not a gel: thickness varies, dye pools, there are pores and scrape marks."""
    h, w, _ = T.shape
    there = 1.0 - T.min(axis=2)
    there = np.clip(there * 6, 0, 1)                       # 0 where clear
    dens = 0.16 * noise(h, w, 46, rng) + 0.09 * noise(h, w, 9, rng) + 0.05 * noise(h, w, 2.2, rng)
    streak = ndi.gaussian_filter(rng.standard_normal((h, w)).astype(np.float32), (1.2, 22))
    dens += 0.07 * streak / (streak.std() + 1e-9)
    g = np.exp(-strength * dens * there)                   # optical density wobble
    out = np.clip(T, 1e-3, 1) ** (density / g[..., None])
    return np.where(there[..., None] > 0, out, T).astype(np.float32)


def cloth(h, w, rng):
    """Cotton sheet: plain weave, slubs, a few slack folds."""
    y, x = np.mgrid[0:h, 0:w].astype(np.float32)
    wob = 1.6 * noise(h, w, 60, rng)
    weave = 0.5 + 0.25 * np.sin(2 * np.pi * (x + wob) / 3.1) + 0.25 * np.sin(2 * np.pi * (y - wob) / 3.4)
    slub = ndi.gaussian_filter(rng.standard_normal((h, w)).astype(np.float32), (0.7, 30))
    slub2 = ndi.gaussian_filter(rng.standard_normal((h, w)).astype(np.float32), (30, 0.7))
    slub = slub / slub.std() + slub2 / slub2.std()
    fold = noise(h, w, 330, rng) + 0.6 * np.sin(2 * np.pi * (x + 0.35 * y + 160 * noise(h, w, 400, rng)) / 1500.0)
    c = 1.0 + 0.030 * (weave - 0.5) + 0.016 * slub + 0.035 * fold + 0.02 * noise(h, w, 1.0, rng)
    return c.astype(np.float32)


def lamp(h, w, cx, cy, r, p=1.3):
    y, x = np.mgrid[0:h, 0:w].astype(np.float32)
    d2 = ((x - cx) ** 2 + (y - cy) ** 2) / (r * r)
    return (1.0 / (1.0 + d2) ** p).astype(np.float32)


def blur3(T, sigma):
    if sigma <= 0.05:
        return T
    return np.stack([ndi.gaussian_filter(T[..., k], sigma) for k in range(3)], axis=-1)


def develop(lin, clothtex, rng, exposure=1.55, glow=0.10, gamma=2.2):
    """Light through cotton: scatter (bloom), film curve, grain."""
    h, w, _ = lin.shape
    lin = lin * clothtex[..., None]
    small = lin[::4, ::4]
    b = np.stack([ndi.gaussian_filter(small[..., k], 14) for k in range(3)], -1)
    b = np.stack([ndi.zoom(b[..., k], 4, order=1)[:h, :w] for k in range(3)], -1)
    lin = (1 - glow) * lin + glow * b
    v = 1.0 - np.exp(-exposure * lin)
    v = v / (1.0 - np.exp(-exposure))                      # 1 -> 1
    v = np.clip(v, 0, 1) ** (1 / gamma)
    v += 0.006 * rng.standard_normal((h, w, 1)).astype(np.float32)
    return Image.fromarray((np.clip(v, 0, 1) * 255 + 0.5).astype(np.uint8))


def chaikin(pts, n=2, closed=True):
    p = np.asarray(pts, dtype=float)
    for _ in range(n):
        q = np.roll(p, -1, axis=0) if closed else p[1:]
        a = p if closed else p[:-1]
        new = np.empty((2 * len(a), 2))
        new[0::2] = 0.75 * a + 0.25 * q
        new[1::2] = 0.25 * a + 0.75 * q
        p = new if closed else np.vstack([p[:1], new, p[-1:]])
    return [tuple(v) for v in p]
