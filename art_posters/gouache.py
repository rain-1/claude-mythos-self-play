"""Gouache poster engine.  A poster is a stack of opaque COATS on cream paper.
Each coat = a mask (drawn flat with PIL at 2x, box-reduced) + a colour (flat, or an HxWx3 field).
What makes it gouache: hand-wobbled edges, flat matte colour with a faint brush drag and mottle,
gradients made by SPATTER (a stipple whose density ramps) instead of smooth blends, dry-brush
break-up where asked, a slightly raised rim, paper tooth over everything.
All coordinates are design px of the final sheet (W x H)."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, map_coordinates, zoom, distance_transform_edt
import os
FD = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fonts')

def rgb(h):
    h = h.lstrip('#'); return np.array([int(h[i:i+2], 16) for i in (0, 2, 4)], np.float32)/255

def font(name, size, wght=None):
    f = ImageFont.truetype(os.path.join(FD, name), int(size))
    if wght is not None:
        try: f.set_variation_by_axes([wght])
        except Exception: pass
    return f

class Sheet:
    def __init__(s, W, H, seed=0, paper='#f3ead6', ss=2):
        s.W, s.H, s.ss = W, H, ss
        s.rng = np.random.default_rng(seed)
        s.img = np.empty((H, W, 3), np.float32); s.img[:] = rgb(paper)
        s.paper = rgb(paper)
        s._n = {}

    # ---------- noise ----------
    def noise(s, sigma, aniso=None, key=None):
        """unit-variance smooth noise at scale sigma px (aniso=(sy,sx) overrides)."""
        k = (sigma, aniso, key)
        if key is not None and k in s._n: return s._n[k]
        sy, sx = aniso if aniso else (sigma, sigma)
        r = int(max(1, min(sy, sx)//2))
        h, w = s.H//r+2, s.W//r+2
        n = gaussian_filter(s.rng.standard_normal((h, w)).astype(np.float32), (sy/r, sx/r))
        n /= n.std()+1e-9
        if r > 1: n = zoom(n, r, order=1)
        n = n[:s.H, :s.W]
        if key is not None: s._n[k] = n
        return n

    # ---------- masks ----------
    def mask(s, fn):
        """fn(draw, S) draws white on black at scale S (multiply every coordinate by S)."""
        im = Image.new('L', (s.W*s.ss, s.H*s.ss), 0)
        fn(ImageDraw.Draw(im), s.ss)
        return np.asarray(im.resize((s.W, s.H), Image.BOX), np.float32)/255

    def wobble(s, m, amp=2.0, scale=60):
        if amp <= 0: return m
        dy = s.noise(scale, key='wy')*amp; dx = s.noise(scale, key='wx')*amp
        yy, xx = np.mgrid[0:s.H, 0:s.W].astype(np.float32)
        return map_coordinates(m, [yy+dy, xx+dx], order=1, mode='nearest')

    # ---------- the coat ----------
    def coat(s, m, colour, wobble=1.6, drag=0.035, mottle=0.03, angle=0.0, dry=0.0, dry_mask=None,
             rim=0.05, opacity=1.0):
        """lay an opaque coat.  colour: (3,) or HxWx3.  dry: 0..1 dry-brush break-up (holes along the drag)."""
        ys, xs = np.where(m > 0.004)
        if len(ys) == 0: return
        y0, y1 = max(ys.min()-6, 0), min(ys.max()+7, s.H); x0, x1 = max(xs.min()-6, 0), min(xs.max()+7, s.W)
        sl = (slice(y0, y1), slice(x0, x1))
        if wobble > 0:
            dy = s.noise(60, key='wy')[sl]*wobble; dx = s.noise(60, key='wx')[sl]*wobble
            yy, xx = np.mgrid[0:y1-y0, 0:x1-x0].astype(np.float32)
            m = m.copy(); m[sl] = map_coordinates(m[sl], [yy+dy, xx+dx], order=1, mode='nearest')
        a = m[sl].copy()
        # brush drag: streaks along `angle` (0 = horizontal)
        st = s.noise(0, aniso=(1.2, 46) if abs(angle) < 0.5 else (46, 1.2), key='drag%d' % (abs(angle) > 0.5))[sl]
        mo = s.noise(90, key='mo')[sl]
        if dry > 0:
            d = dry if dry_mask is None else dry*dry_mask[sl]
            fine = s.noise(0, aniso=(0.9, 22) if abs(angle) < 0.5 else (22, 0.9), key='dry%d' % (abs(angle) > 0.5))[sl]
            a *= np.clip((fine + 1.6 - 3.2*d)/0.5, 0, 1)
        col = np.asarray(colour, np.float32)
        col = col[sl] if col.ndim == 3 else col[None, None, :]
        v = 1 + drag*st + mottle*mo
        if rim > 0:   # paint is a little thicker (darker) just inside its edge
            e = gaussian_filter(a, 2.5); v = v - rim*np.clip(a-e, 0, 1)*2
        c = np.clip(col*v[..., None], 0, 1)
        a = (a*opacity)[..., None]
        s.img[sl] = s.img[sl]*(1-a) + c*a

    def spatter(s, m, colour, density, size=1.6, seed=None, **kw):
        """stipple `colour` inside mask m with probability field density (HxW in 0..1): the poster gradient."""
        rng = np.random.default_rng(seed if seed is not None else s.rng.integers(1 << 30))
        r = max(1, int(round(size)))
        dn = density[::r, ::r]
        dots = (rng.random(dn.shape) < dn).astype(np.float32)
        if r > 1: dots = np.kron(dots, np.ones((r, r), np.float32))[:s.H, :s.W]
        dots = np.clip(gaussian_filter(dots, 0.6*size)*1.9, 0, 1)
        s.coat(m*dots, colour, wobble=0, rim=0, **kw)

    # ---------- type ----------
    def text_mask(s, items):
        """items: list of (x, y, string, font_name, size, anchor[, wght[, tracking]])"""
        def fn(d, S):
            for it in items:
                x, y, t, fnm, sz, anc = it[:6]
                wg = it[6] if len(it) > 6 else None; tr = it[7] if len(it) > 7 else 0
                f = font(fnm, sz*S, wg)
                if tr:
                    widths = [d.textlength(ch, font=f) for ch in t]
                    cap = -f.getbbox('H', anchor='ls')[1] if anc[1] == 't' else 0
                    tot = sum(widths)+tr*S*(len(t)-1)
                    xx = x*S - (tot/2 if anc[0] == 'm' else tot if anc[0] == 'r' else 0)
                    for ch, wd in zip(t, widths):
                        d.text((xx, y*S+cap), ch, font=f, fill=255, anchor='ls'); xx += wd+tr*S
                else:
                    d.text((x*S, y*S), t, font=f, fill=255, anchor=anc)
        return s.mask(fn)

    # ---------- finish ----------
    def finish(s, tooth=0.035, fibre=0.02, age=0.0):
        g = s.rng.standard_normal((s.H, s.W)).astype(np.float32)
        t = gaussian_filter(g, 0.8); t /= t.std()
        f = s.noise(0, aniso=(0.7, 9)) * 0.5 + s.noise(0, aniso=(9, 0.7))*0.5
        v = 1 + tooth*t + fibre*f
        out = s.img*v[..., None]
        if age > 0:
            yy, xx = np.mgrid[0:s.H, 0:s.W].astype(np.float32)
            r = np.hypot((xx/s.W-0.5)*2, (yy/s.H-0.5)*2)
            out = out*(1-age*np.clip(r-0.9, 0, 1)[..., None]*np.array([0.3, 0.5, 0.9], np.float32))
        return (np.clip(out, 0, 1)*255+0.5).astype(np.uint8)

def ramp(H, W, y0, y1, p=1.0):
    """0 at y0 -> 1 at y1 (rows), as an HxW field."""
    t = np.clip((np.arange(H, dtype=np.float32)-y0)/(y1-y0), 0, 1)**p
    return np.repeat(t[:, None], W, 1)

def save(arr, path, small=None):
    im = Image.fromarray(arr); im.save(path, optimize=True)
    if small: im.resize((small, int(arr.shape[0]*small/arr.shape[1])), Image.LANCZOS).save(path.replace('.png', '_small.png'))
