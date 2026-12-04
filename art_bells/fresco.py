"""fresco.py — a small buon-fresco engine.

Draw flat tempera shapes with a sinopia-brown contour on a supersampled PIL canvas (Wall),
then let the wall age: hand wobble, pigment mottling and fading, lime bloom, plaster grain,
day-joins (giornate), craquelure, and losses where the rough coat and the red underdrawing show.
"""
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy import ndimage as ndi

SINOPIA = (112, 52, 38)
CONTOUR = (74, 48, 40)
PLASTER = (232, 222, 200)
ARRICCIO = (196, 180, 152)

SERIF = "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf"
SERIF_B = "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf"
SERIF_I = "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"


def noise(shape, cell, rng, octaves=1, fall=0.5):
    """smooth value noise in [-1,1], coarsest cell size 'cell' px"""
    H, W = shape
    out = np.zeros(shape, np.float32)
    amp = 1.0; tot = 0.0
    for o in range(octaves):
        c = max(1.0, cell / 2 ** o)
        h = int(np.ceil(H / c)) + 3; w = int(np.ceil(W / c)) + 3
        g = rng.standard_normal((h, w)).astype(np.float32)
        im = Image.fromarray(g).resize((int(w * c), int(h * c)), Image.BICUBIC)
        a = np.asarray(im)[int(c):int(c) + H, int(c):int(c) + W]
        out += amp * a; tot += amp; amp *= fall
    out /= tot
    return np.clip(out / (out.std() * 2.5 + 1e-6), -1, 1)


class Wall:
    def __init__(self, W, ss=2, ground=PLASTER, seed=1):
        self.W = W; self.ss = ss; self.S = W * ss
        self.k = self.S / 4096.0          # design units are pixels of a 4096 wall
        self.img = Image.new("RGB", (self.S, self.S), ground)
        self.ink = Image.new("L", (self.S, self.S), 0)      # contour layer (for the sinopia)
        self.d = ImageDraw.Draw(self.img)
        self.di = ImageDraw.Draw(self.ink)
        self.rng = np.random.default_rng(seed)

    def _p(self, pts):
        return [(x * self.k, y * self.k) for x, y in pts]

    def poly(self, pts, fill, edge=CONTOUR, ew=2.6, ink=True):
        P = self._p(pts)
        self.d.polygon(P, fill=fill)
        if edge is not None and ew > 0:
            w = max(1, int(round(ew * self.k)))
            self.d.line(P + [P[0]], fill=edge, width=w, joint="curve")
            if ink:
                self.di.line(P + [P[0]], fill=255, width=w, joint="curve")

    def line(self, pts, fill=CONTOUR, w=2.6, ink=False):
        P = self._p(pts)
        ww = max(1, int(round(w * self.k)))
        self.d.line(P, fill=fill, width=ww, joint="curve")
        if ink:
            self.di.line(P, fill=255, width=ww, joint="curve")

    def disc(self, x, y, r, fill, edge=CONTOUR, ew=2.6):
        k = self.k
        self.d.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], fill=fill,
                       outline=edge, width=max(1, int(round(ew * k))) if edge else 0)

    def arch(self, x, y, w, h, fill, edge=CONTOUR, ew=2.0):
        """round-headed opening, (x,y) = bottom centre"""
        n = 10
        pts = [(x - w / 2, y), (x - w / 2, y - h + w / 2)]
        pts += [(x - w / 2 * np.cos(t), y - h + w / 2 - w / 2 * np.sin(t)) for t in np.linspace(0, np.pi, n)[1:-1]]
        pts += [(x + w / 2, y - h + w / 2), (x + w / 2, y)]
        self.poly(pts, fill, edge, ew, ink=False)

    def text(self, x, y, s, size, fill, font=SERIF, anchor="mm", spacing=0.0):
        f = ImageFont.truetype(font, int(size * self.k))
        if spacing:
            # letter-spaced capitals
            widths = [f.getlength(ch) for ch in s]
            total = sum(widths) + spacing * size * self.k * (len(s) - 1)
            x0 = x * self.k - total / 2
            for ch, wd in zip(s, widths):
                self.d.text((x0, y * self.k), ch, font=f, fill=fill, anchor="lm")
                x0 += wd + spacing * size * self.k
        else:
            self.d.text((x * self.k, y * self.k), s, font=f, fill=fill, anchor=anchor)

    # ------------------------------------------------------------------ ageing
    def age(self, box=None, losses=5, cracks=9, fade=1.0, seed=7, loss_seeds=None):
        """returns the finished wall as a uint8 array (W, W, 3). box = painted field (x0,y0,x1,y1) in design px"""
        rng = np.random.default_rng(seed)
        W = self.W
        im = self.img.resize((W, W), Image.LANCZOS)
        ink = self.ink.resize((W, W), Image.LANCZOS)
        a = np.asarray(im).astype(np.float32) / 255.0
        ink = np.asarray(ink).astype(np.float32) / 255.0
        u = W / 4096.0
        yy, xx = np.mgrid[0:W, 0:W].astype(np.float32)

        # 1. the hand: a slow wobble of every edge
        dx = noise((W, W), 130 * u, rng, 2) * 2.2 * u
        dy = noise((W, W), 130 * u, rng, 2) * 2.2 * u
        coords = np.stack([yy + dy, xx + dx])
        a = np.stack([ndi.map_coordinates(a[..., c], coords, order=1, mode="nearest") for c in range(3)], -1)
        ink = ndi.map_coordinates(ink, coords, order=1, mode="nearest")
        del coords

        plaster = np.array(PLASTER, np.float32) / 255.0
        lum = a @ np.array([0.3, 0.59, 0.11], np.float32)
        sat = a.max(-1) - a.min(-1)

        # 2. pigment: brush mottle (streaky), stronger in saturated paint
        streak = noise((W, W), 46 * u, rng, 3)
        fine = noise((W, W), 7 * u, rng, 2)
        hh = int(np.ceil(W / (5 * u))) + 2; ww = int(np.ceil(W / (70 * u))) + 2
        brush = np.asarray(Image.fromarray(rng.standard_normal((hh, ww)).astype(np.float32)).resize((W, W), Image.BICUBIC))
        brush = np.clip(brush / 2.5, -1, 1)
        m = 1.0 + (0.06 * streak + 0.035 * fine + 0.05 * brush) * (0.5 + 1.6 * sat)
        a *= m[..., None]

        # 3. fading: patches where the colour has sunk back towards the lime
        patch = noise((W, W), 520 * u, rng, 3)
        f = np.clip(0.10 + 0.13 * patch, 0, 0.3) * fade
        blue = np.clip((a[..., 2] - a[..., 0]) * 4.0, 0, 1)          # azurite, laid a secco, has flaked
        flake = (noise((W, W), 5 * u, rng, 1) > 0.55) & (noise((W, W), 90 * u, rng, 2) > -0.1)
        flake = ndi.gaussian_filter(flake.astype(np.float32), 0.8 * u)
        f = np.clip(f + 0.5 * blue * flake * fade, 0, 0.75)
        a = a * (1 - f[..., None]) + plaster * f[..., None]

        # 4. day-joins: big patches, each a hair lighter or darker, with a seam
        npatch = 9
        px = rng.uniform(0, W, npatch); py = rng.uniform(0, W, npatch)
        wob = noise((W, W), 260 * u, rng, 2) * 150 * u
        dist = np.stack([np.hypot(xx - px[i] + wob, yy - py[i] - wob) for i in range(npatch)])
        lab = dist.argmin(0)
        ds = np.sort(dist, 0)
        seam = np.exp(-((ds[1] - ds[0]) / (2.2 * u)) ** 2)
        del dist, ds
        tone = (1.0 + rng.uniform(-0.022, 0.022, npatch))[lab]
        a *= tone[..., None]
        a *= (1 - 0.09 * seam)[..., None]

        # 5. plaster grain, pits, trowel
        grain = noise((W, W), 2.2 * u, rng, 2)
        trowel = noise((W, W), 900 * u, rng, 1) * 0.5 + noise((W, W), 60 * u, rng, 2) * 0.5
        a *= (1 + 0.035 * grain + 0.02 * trowel)[..., None]
        pn = noise((W, W), 5 * u, rng, 2)
        pits = np.clip((pn - 0.80) * 6, 0, 1) * np.clip(0.5 + noise((W, W), 200 * u, rng, 2), 0, 1)
        a *= (1 - 0.30 * pits)[..., None]

        # 6. craquelure
        cr = Image.new("L", (W, W), 0)
        dcr = ImageDraw.Draw(cr)
        for c in range(cracks):
            x, y = rng.uniform(0.05, 0.95, 2) * W
            th = rng.uniform(0, 2 * np.pi)
            stack = [(x, y, th, rng.integers(40, 130))]
            while stack:
                x, y, th, n = stack.pop()
                pts = [(x, y)]
                for i in range(n):
                    th += rng.normal(0, 0.11)
                    x += np.cos(th) * 9 * u; y += np.sin(th) * 9 * u
                    pts.append((x, y))
                    if rng.random() < 0.012 and len(stack) < 3:
                        stack.append((x, y, th + rng.choice([-1, 1]) * rng.uniform(0.6, 1.3), rng.integers(30, 90)))
                dcr.line(pts, fill=255, width=max(1, int(round(2.0 * u))))
        cr = np.asarray(cr.filter(ImageFilter.GaussianBlur(0.5 * u))).astype(np.float32) / 255.0
        lip = np.roll(cr, int(max(1, round(1.6 * u))), 0)                 # a lit lip under each crack
        a *= (1 - 0.42 * cr)[..., None]
        a += 0.05 * np.clip(lip - cr, 0, 1)[..., None]

        # 7. losses: the intonaco has fallen; rough coat + red underdrawing
        if losses:
            ln = noise((W, W), 300 * u, rng, 4, 0.55)
            mask = np.zeros((W, W), np.float32)
            if loss_seeds is None:
                loss_seeds = [(rng.uniform(0.04, 0.96), rng.uniform(0.04, 0.96), rng.uniform(0.03, 0.07)) for _ in range(losses)]
            for (lx, ly, lr) in loss_seeds:
                dd = np.hypot(xx - lx * W, yy - ly * W) / (lr * W)
                mask = np.maximum(mask, (dd * (1 + 0.55 * ln) < 1).astype(np.float32))
            edge = ndi.gaussian_filter(mask, 1.0 * u)
            rough = noise((W, W), 3.5 * u, rng, 3, 0.7)
            arr = np.array(ARRICCIO, np.float32) / 255.0
            base = arr * (1 + 0.16 * rough + 0.07 * streak)[..., None]
            sin = np.clip(ndi.gaussian_filter(ink, 1.2 * u) * 1.6, 0, 1) * (0.55 + 0.3 * noise((W, W), 20 * u, rng, 2))
            sin = np.clip(sin, 0, 1)
            base = base * (1 - sin[..., None]) + (np.array(SINOPIA, np.float32) / 255.0) * sin[..., None]
            # shadow of the broken edge (light from upper left)
            sh = np.clip(np.roll(np.roll(1 - mask, int(5 * u), 0), int(4 * u), 1) * mask, 0, 1)
            sh = ndi.gaussian_filter(sh, 2.5 * u)
            base *= (1 - 0.35 * sh)[..., None]
            a = a * (1 - edge[..., None]) + base * edge[..., None]
            rim = np.clip(ndi.gaussian_filter(mask, 3 * u) - mask, 0, 1)   # pale lime lip outside
            a += 0.10 * rim[..., None]

        # 8. chalk: lift the darks, calm the chroma a little
        a = 0.06 + 0.94 * np.clip(a, 0, 1)
        g = (a @ np.array([0.3, 0.59, 0.11], np.float32))[..., None]
        a = g + (a - g) * 0.94
        return (np.clip(a, 0, 1) * 255 + 0.5).astype(np.uint8)


def mix(c1, c2, t):
    return tuple(int(round(a + (b - a) * t)) for a, b in zip(c1, c2))


def cosmati_band(wall, x0, y0, x1, y1, t, colours, ground=(226, 214, 190), seed=3):
    """a painted frame: band of width t around the rectangle, with a row of lozenges and dots"""
    rng = np.random.default_rng(seed)
    red, blue, gold, dark = colours
    for (a, b, c, d) in [(0, 0, 4096, y0), (0, y1, 4096, 4096), (0, 0, x0, 4096), (x1, 0, 4096, 4096)]:
        wall.poly([(a, b), (c, b), (c, d), (a, d)], PLASTER, edge=None)
    for (a, b, c, d) in [(x0, y0, x1, y0 + t), (x0, y1 - t, x1, y1), (x0, y0, x0 + t, y1), (x1 - t, y0, x1, y1)]:
        wall.poly([(a, b), (c, b), (c, d), (a, d)], ground, edge=dark, ew=3)
    def run(xa, ya, xb, yb, horizontal):
        L = (xb - xa) if horizontal else (yb - ya)
        n = int(round(L / (t * 1.0)))
        step = L / n
        for i in range(n):
            cx = xa + (i + .5) * step if horizontal else xa
            cy = ya if horizontal else ya + (i + .5) * step
            r = t * 0.36
            col = [red, blue][i % 2]
            wall.poly([(cx - r, cy), (cx, cy - r), (cx + r, cy), (cx, cy + r)], col, edge=dark, ew=2)
            wall.disc(cx, cy, t * 0.085, gold, edge=None)
            # little triangles between lozenges
            ex = cx + step / 2 if horizontal else cx
            ey = cy if horizontal else cy + step / 2
            if i < n - 1:
                wall.disc(ex, ey, t * 0.10, dark, edge=None)
    run(x0 + t, y0 + t / 2, x1 - t, y0 + t / 2, True)
    run(x0 + t, y1 - t / 2, x1 - t, y1 - t / 2, True)
    run(x0 + t / 2, y0 + t, x0 + t / 2, y1 - t, False)
    run(x1 - t / 2, y0 + t, x1 - t / 2, y1 - t, False)
    for (cx, cy) in [(x0 + t / 2, y0 + t / 2), (x1 - t / 2, y0 + t / 2), (x0 + t / 2, y1 - t / 2), (x1 - t / 2, y1 - t / 2)]:
        wall.disc(cx, cy, t * 0.30, gold, edge=dark, ew=2)
        wall.disc(cx, cy, t * 0.13, red, edge=None)
