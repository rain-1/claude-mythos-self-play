"""TIME-EXPOSURE engine: a night photograph taken on a tripod with the shutter held open.

The plate is linear light.  A moving lamp is deposited as samples that are UNIFORM IN TIME,
so brightness along a trail is dwell time (1/speed) -- nothing else decides it.
    Plate(W, H)            three width classes of light (hair, line, lamp) + a background
    .trail(x, y, rgb, w)   deposit time-uniform samples (arrays), w = class 0/1/2
    .occlude(mask)         a dark thing in front of everything laid so far
    .develop()             lens (line spread, veiling glare, aperture spikes), sensor noise, film curve
"""
import numpy as np
from numba import njit, prange
from scipy.ndimage import gaussian_filter, zoom
from PIL import Image


@njit(cache=True)
def _splat(L, x, y, r, g, b):
    H, W, _ = L.shape
    for i in range(x.shape[0]):
        xf = x[i]; yf = y[i]
        if not (xf >= 0.0 and yf >= 0.0 and xf < W - 1.001 and yf < H - 1.001):
            continue
        x0 = int(xf); y0 = int(yf)
        fx = xf - x0; fy = yf - y0
        w00 = (1 - fx) * (1 - fy); w10 = fx * (1 - fy); w01 = (1 - fx) * fy; w11 = fx * fy
        L[y0, x0, 0] += r[i] * w00; L[y0, x0, 1] += g[i] * w00; L[y0, x0, 2] += b[i] * w00
        L[y0, x0 + 1, 0] += r[i] * w10; L[y0, x0 + 1, 1] += g[i] * w10; L[y0, x0 + 1, 2] += b[i] * w10
        L[y0 + 1, x0, 0] += r[i] * w01; L[y0 + 1, x0, 1] += g[i] * w01; L[y0 + 1, x0, 2] += b[i] * w01
        L[y0 + 1, x0 + 1, 0] += r[i] * w11; L[y0 + 1, x0 + 1, 1] += g[i] * w11; L[y0 + 1, x0 + 1, 2] += b[i] * w11


def blur(a, s):
    """Gaussian blur of an HxWx3 (or HxW) float image; big sigmas on a reduced copy."""
    if s <= 0: return a
    f = 1
    while s / f > 6 and min(a.shape[:2]) // (f * 2) > 16: f *= 2
    if f == 1:
        sg = (s, s, 0) if a.ndim == 3 else (s, s)
        return gaussian_filter(a, sg, mode='nearest')
    H, W = a.shape[:2]
    Hc, Wc = H // f * f, W // f * f
    if a.ndim == 3:
        small = a[:Hc, :Wc].reshape(Hc // f, f, Wc // f, f, 3).mean((1, 3))
        small = gaussian_filter(small, (s / f, s / f, 0), mode='nearest')
        out = zoom(small, (H / small.shape[0], W / small.shape[1], 1), order=1)
    else:
        small = a[:Hc, :Wc].reshape(Hc // f, f, Wc // f, f).mean((1, 3))
        small = gaussian_filter(small, (s / f, s / f), mode='nearest')
        out = zoom(small, (H / small.shape[0], W / small.shape[1]), order=1)
    return out.astype(np.float32)


def noise(H, W, scale, seed, octaves=4):
    """smooth value noise in [-1, 1], several octaves"""
    rng = np.random.default_rng(seed)
    out = np.zeros((H, W), np.float32); amp = 1.0; tot = 0.0
    for o in range(octaves):
        s = max(2.0, scale / 2 ** o)
        h, w = int(H / s) + 3, int(W / s) + 3
        g = rng.standard_normal((h, w)).astype(np.float32)
        z = zoom(g, (H / (h - 2.0), W / (w - 2.0)), order=3)[:H, :W]
        out += amp * z; tot += amp; amp *= 0.5
    out /= tot
    return np.clip(out / (2.2 * out.std() + 1e-9), -1, 1)


class Plate:
    WIDTHS = (0.75, 1.5, 3.2)          # line-spread sigma of the three light classes, px at 4096

    def __init__(self, W, H, k=1.0):
        self.W, self.H = W, H
        self.k = k * W / 4096.0        # scale factor for all pixel sizes
        self.Ls = [np.zeros((H, W, 3), np.float32) for _ in self.WIDTHS]
        self.bg = np.zeros((H, W, 3), np.float32)
        self.pts = np.zeros((H, W, 3), np.float32)       # point lamps that get aperture spikes

    def trail(self, x, y, rgb, w=1, gain=1.0):
        x = np.ascontiguousarray(x, np.float32); y = np.ascontiguousarray(y, np.float32)
        rgb = np.asarray(rgb, np.float32)
        if rgb.ndim == 1: rgb = np.broadcast_to(rgb, (x.shape[0], 3))
        rgb = rgb * np.float32(gain)
        _splat(self.Ls[w], x, y, np.ascontiguousarray(rgb[:, 0]), np.ascontiguousarray(rgb[:, 1]), np.ascontiguousarray(rgb[:, 2]))

    def lamp(self, x, y, rgb, gain=1.0):
        x = np.atleast_1d(np.asarray(x, np.float32)); y = np.atleast_1d(np.asarray(y, np.float32))
        rgb = np.asarray(rgb, np.float32)
        if rgb.ndim == 1: rgb = np.broadcast_to(rgb, (x.shape[0], 3))
        rgb = rgb * np.float32(gain)
        _splat(self.pts, x, y, np.ascontiguousarray(rgb[:, 0]), np.ascontiguousarray(rgb[:, 1]), np.ascontiguousarray(rgb[:, 2]))

    def light(self):
        """all light laid so far, with the line spread of each class (no glare yet)"""
        out = np.zeros((self.H, self.W, 3), np.float32)
        for L, s in zip(self.Ls, self.WIDTHS):
            if L.any(): out += blur(L, s * self.k) * np.float32((s / self.WIDTHS[0]) ** 0.0)
        if self.pts.any(): out += blur(self.pts, 1.6 * self.k)
        return out

    def occlude(self, mask, keep=0.0):
        """mask in [0,1] (HxW): a dark object in front of everything laid so far"""
        t = (1 - mask * (1 - keep)).astype(np.float32)[..., None]
        for L in self.Ls: L *= t
        self.pts *= t; self.bg *= t

    def spikes(self, n=6, length=220, rot=0.26, strength=0.05):
        """aperture diffraction spikes on the point lamps (FFT convolution with a star kernel)"""
        if not self.pts.any(): return 0
        f = 2; H, W = self.H // f, self.W // f
        small = self.pts[:H * f, :W * f].reshape(H, f, W, f, 3).sum((1, 3))
        Lk = int(length * self.k / f); K = np.zeros((2 * Lk + 1, 2 * Lk + 1), np.float32)
        r = np.arange(1, Lk + 1)
        for j in range(n):
            a = rot + np.pi * j / n * (2 if n % 2 == 0 else 1)
            for sgn in (1, -1):
                xs = Lk + sgn * r * np.cos(a); ys = Lk + sgn * r * np.sin(a)
                np.add.at(K, (np.round(ys).astype(int), np.round(xs).astype(int)), (1.0 / r) * np.exp(-r / (0.45 * Lk)))
        K *= strength / K.sum() * 8
        from scipy.signal import fftconvolve
        out = np.stack([fftconvolve(small[..., c], K, mode='same') for c in range(3)], -1)
        out = np.clip(out, 0, None)
        return zoom(out, (self.H / H, self.W / W, 1), order=1).astype(np.float32) / (f * f) * 4

    def develop(self, exposure=1.0, glare=(0.22, 0.10, 0.05, 0.03), grain=0.012, seed=0, spikes=True,
                extra=None, toe=0.0, vignette=0.25):
        L = self.light()
        k = self.k
        g = L.copy()
        for wgt, s in zip(glare, (4, 14, 50, 180)):
            g += np.float32(wgt) * blur(L, s * k)
        if spikes: g = g + self.spikes()
        img = self.bg + g
        if extra is not None: img = img + extra
        H, W = self.H, self.W
        yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
        r2 = ((xx - W / 2) / (W / 2)) ** 2 + ((yy - H / 2) / (H / 2)) ** 2
        img = img * (1 - vignette * np.clip(r2 / 2, 0, 1) ** 1.3)[..., None]
        img = img * np.float32(exposure)
        rng = np.random.default_rng(seed)
        # sensor: shot noise ~ sqrt(signal) + read noise, a little chroma
        n1 = rng.standard_normal((H, W, 1)).astype(np.float32)
        n3 = rng.standard_normal((H, W, 3)).astype(np.float32)
        img = img + grain * (0.35 + np.sqrt(np.clip(img, 0, 4))) * (0.8 * n1 + 0.35 * n3)
        img = np.clip(img, 0, None)
        # film curve: shoulder that lets saturated lights go to white slowly, keeps hue in the halo
        lum = img.max(-1, keepdims=True)
        out = 1 - np.exp(-img)
        white = np.clip((lum - 2.5) / 6.0, 0, 1) ** 1.2          # only very hot cores bleach
        out = out + (1 - out) * white
        out = np.clip(out, 0, 1) ** (1 / 2.2)
        if toe: out = np.clip((out - toe) / (1 - toe), 0, 1)
        return out

    @staticmethod
    def save(out, path, size=None):
        im = Image.fromarray((np.clip(out, 0, 1) * 255 + 0.5).astype(np.uint8))
        if size: im = im.resize(size, Image.LANCZOS)
        im.save(path)
        return im


def reflect(img, y0, depth, seed=0, shift=26, vblur=9, fade=0.62, tint=(0.80, 0.90, 1.0), ripple=1.0):
    """mirror the strip above row y0 into the `depth` rows below it: rippled, smeared vertically, dimmed.
    img is linear light HxWx3; returns the reflected strip."""
    H, W, _ = img.shape
    d = min(depth, y0)
    src = img[y0 - d:y0][::-1].copy()
    # ripples get coarser toward the viewer
    out = np.empty_like(src)
    nz = noise(d, W, 60, seed, 3)
    rows = np.arange(d)
    amp = ripple * shift * (0.15 + 0.85 * rows / max(d - 1, 1))
    fine = np.random.default_rng(seed).standard_normal((d, 1)).astype(np.float32)
    fine = gaussian_filter(fine, (1.2, 0))
    xs = np.arange(W)[None, :] + amp[:, None] * (0.6 * nz + 0.8 * fine)
    xi = np.clip(xs, 0, W - 1.001); x0 = xi.astype(np.int32); fx = (xi - x0)[..., None].astype(np.float32)
    rr = np.arange(d)[:, None]
    out = src[rr, x0] * (1 - fx) + src[rr, x0 + 1] * fx
    out = gaussian_filter(out, (vblur, 0.6, 0), mode='nearest')
    f = fade * (1 - 0.35 * rows / max(d - 1, 1))
    return (out * f[:, None, None] * np.asarray(tint, np.float32)).astype(np.float32)
