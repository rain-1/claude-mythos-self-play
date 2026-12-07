"""What the Mountain Gains, the Cliff Loses.  MO 417026: is the integral of 1/(x^x^...^x) (n x's)
increasing along even n?  Every wire is the graph of 1/(x^^n) on true linear axes (1 unit = 1 unit), so
every cell's area is a difference of two of the integrals."""
import sys, numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from math import e, exp, log, pi, cos, sin
import cloisonne as cl

S = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
W, H = 3072, 3840
ss = 2; k = S * ss
U = 1180.0                      # px per unit, both axes
X0, Y0 = 150.0, H - 260.0       # origin (x=0, y=0) on the panel
XMAX = (W - 150 - X0) / U; YMAX = (Y0 - 150) / U
NMAX = 40
def tower(x, n):
    lx = np.log(x); y = np.ones_like(x)
    for _ in range(n):
        y = np.exp(np.minimum(y * lx, 700.0))
    return y
xs = np.unique(np.r_[np.geomspace(1e-7, 0.02, 400), np.linspace(0.02, 0.2, 1200), np.linspace(0.2, XMAX, 4000)])
curves = {n: 1.0 / tower(xs, n) for n in range(1, NMAX + 2)}
def limit_even(x):                   # 1 / (limit of the even towers)
    out = np.zeros_like(x)
    for i, v in enumerate(x):
        if v > exp(1 / e): out[i] = 0.0; continue
        if v >= exp(-e):
            y = 1.0 if v <= 1 else 1.0
            for _ in range(200000):
                y2 = v ** y
                if abs(y2 - y) < 1e-14: break
                y = y2
            out[i] = 1 / y
        else:
            a = 1.0
            for _ in range(200000):
                a2 = v ** (v ** a)
                if abs(a2 - a) < 1e-14: break
                a = a2
            out[i] = 1 / a
    return out
def limit_odd(x):                    # 1 / (limit of the odd towers), differs only for x < e^-e
    out = np.zeros_like(x)
    for i, v in enumerate(x):
        if v >= exp(-e): out[i] = np.nan; continue
        b = v
        for _ in range(200000):
            b2 = v ** (v ** b)
            if abs(b2 - b) < 1e-15: break
            b = b2
        out[i] = 1 / b
    return out
import os
if os.path.exists('math/limit_curves.npz'):
    z = np.load('math/limit_curves.npz'); Le, Lo = z['Le'], z['Lo']
else:
    Le = limit_even(xs); Lo = limit_odd(xs); np.savez('math/limit_curves.npz', Le=Le, Lo=Lo)
Lo = np.where(np.isnan(Lo), Le, Lo)

px = lambda x: X0 + U * x
py = lambda y: Y0 - U * np.minimum(y, YMAX + 0.3)
col = Image.new('RGB', (int(W * k), int(H * k)), (0, 0, 0)); wire = Image.new('L', col.size, 0)
dc = ImageDraw.Draw(col); dw = ImageDraw.Draw(wire)
ww = lambda w: max(2, int(round(w * k)))
def band(lo, hi, fill, m=None):
    """fill between two curves (arrays over xs), where hi > lo"""
    m = np.ones_like(xs, bool) if m is None else m
    idx = np.flatnonzero(m)
    if len(idx) < 2: return
    P = [(px(xs[i]) * k, float(py(hi[i])) * k) for i in idx] + [(px(xs[i]) * k, float(py(lo[i])) * k) for i in idx[::-1]]
    dc.polygon(P, fill=fill)
def line(c, m=None, w=2.4):
    m = np.ones_like(xs, bool) if m is None else m
    idx = np.flatnonzero(m & (c <= YMAX + 0.25))
    if len(idx) < 2: return
    dw.line([(px(xs[i]) * k, float(py(c[i])) * k) for i in idx], fill=255, width=ww(w), joint='curve')
def lerp(c0, c1, t): return tuple(int(c0[i] + (c1[i] - c0[i]) * t) for i in range(3))
def ramp(stops, t):
    t = min(max(t, 0), 1) * (len(stops) - 1); i = min(int(t), len(stops) - 2); return lerp(stops[i], stops[i + 1], t - i)

left = xs <= 1.0; right = xs >= 1.0
zero = np.zeros_like(xs); top = np.full_like(xs, YMAX + 0.3)
# sky
SKY = [(18, 30, 96), (30, 70, 150), (60, 124, 190), (130, 180, 214), (206, 222, 214), (250, 232, 180), (252, 214, 150)]
band(zero, top, SKY[0])
odd = [n for n in range(1, NMAX + 2, 2)]
band(curves[1] * 0, curves[1], SKY[1], None)                      # below 1/x everywhere: open sky
for j, n in enumerate(odd[:-1]):                                   # left of 1: strata between odd towers
    band(curves[odd[j + 1]], curves[n], ramp(SKY[1:], (j + 1) / len(odd) * 1.0 if j < 6 else 0.45 + 0.55 * j / len(odd)), left)
band(Lo, curves[odd[-1]], SKY[-1], left)
band(Le, Lo, (206, 44, 40), xs < exp(-e))                           # the crevice between the two limits
# mountain: strata between even towers, left of 1
ROCK = [(40, 110, 84), (86, 150, 92), (170, 190, 100), (232, 196, 96), (238, 150, 80), (222, 104, 86), (190, 84, 120), (150, 96, 160), (176, 150, 204), (226, 220, 236)]
even = [n for n in range(2, NMAX + 1, 2)]
band(zero, curves[2], ROCK[0], left)
for j, n in enumerate(even[:-1]):
    band(curves[n], curves[even[j + 1]], ramp(ROCK[1:], j / (len(even) - 1)), left)
band(curves[even[-1]], Le, (250, 250, 246), left)                  # every storey after the 40th: snow
# cliff side: what each storey loses, right of 1
SEA = [(8, 96, 104), (14, 128, 128), (36, 158, 150), (88, 186, 168), (150, 210, 186), (206, 232, 206)]
band(curves[2], curves[1], (6, 70, 88), right)
band(zero, curves[2], (0, 0, 0), right)
for j, n in enumerate(even[:-1]):
    band(curves[even[j + 1]], curves[n], ramp(SEA, j / (len(even) - 1)), right)
band(Le, curves[even[-1]], (236, 244, 236), right)                 # foam: everything after the 40th
band(zero, Le, ROCK[0], right)                                     # the headland that is never lost
# wires
for n in odd: line(curves[n], left if n > 1 else None)
for n in even: line(curves[n])
line(Le, xs <= exp(1 / e), 3.0); line(Lo, xs < exp(-e), 3.0)
xc = px(exp(1 / e)) * k
dw.line([(xc, float(py(1 / e)) * k), (xc, Y0 * k)], fill=255, width=ww(3.0))
dw.line([(X0 * k, Y0 * k), ((W - 150) * k, Y0 * k)], fill=255, width=ww(3.0))
if len(sys.argv) > 3:
    col.resize((W // 3, H // 3)).save('flat.png'); wire.resize((W // 3, H // 3)).save('wire.png'); sys.exit()

# ---------------- ornament (not data): scales on the rock, stars, cloud wisps ----------------
rng = np.random.default_rng(3)
Zw, Zh = col.size
rockmask = Image.new('L', col.size, 0); dm = ImageDraw.Draw(rockmask)
i1 = np.flatnonzero(left); i2 = np.flatnonzero(right & (xs <= exp(1 / e)))
P = [(px(xs[i]) * k, float(py(curves[2][i])) * k) for i in i1] + [(px(xs[i]) * k, float(py(Le[i])) * k) for i in i2] + [(px(exp(1 / e)) * k, Y0 * k), (X0 * k, Y0 * k)]
dm.polygon(P, fill=255)
rm = np.asarray(rockmask) > 0
rm = ndi.binary_erosion(rm, iterations=int(4 * k))
sc_c = Image.new('RGB', col.size, ROCK[0]); sc_w = Image.new('L', col.size, 0)
d1 = ImageDraw.Draw(sc_c); d2 = ImageDraw.Draw(sc_w)
R = 74.0
G2 = [(40, 110, 84), (30, 92, 78), (58, 128, 92)]
row = 0
for y in np.arange(Y0 - U * 1.5, Y0 + R, R * 0.5):
    for x in np.arange(X0 - R + (row % 2) * R, W, 2 * R):
        for j, f in enumerate((1.0, 0.70, 0.40)):
            r = R * f
            d1.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], fill=G2[(j + row) % 3])
            d2.ellipse([(x - r - 2) * k, (y - r - 2) * k, (x + r + 2) * k, (y + r + 2) * k], fill=0) if j == 0 else None
            d2.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], outline=255, width=ww(2.2))
    row += 1
rmask = Image.fromarray((rm * 255).astype(np.uint8))
col.paste(sc_c, mask=rmask); wire.paste(sc_w, mask=rmask); del sc_c, sc_w

# the moon: a disc whose area is the limit of the integrals, 1.91873 square units; rim wires at the
# areas of the 4th tower (1.83484, inside) and the 2nd (1.99545, outside)
I4, IINF, I2 = 1.83483669, 1.91873105, 1.99544843
mx, my = px(1.50), float(py(1.93))
def disc(A, fill, w=2.6):
    r = U * (A / pi) ** 0.5
    if fill: dc.ellipse([(mx - r) * k, (my - r) * k, (mx + r) * k, (my + r) * k], fill=fill)
    dw.ellipse([(mx - r) * k, (my - r) * k, (mx + r) * k, (my + r) * k], outline=255, width=ww(w))
disc(I2, (120, 150, 206)); disc(IINF, (250, 226, 150)); disc(I4, (248, 244, 226))
rmoon = U * (I4 / pi) ** 0.5
# stars and wisps in the open sky (above 1/x, outside the moon)
def insky(x, y, pad=40):
    xv = (x - X0) / U; yv = (Y0 - y) / U
    return xv > 0.05 and yv < YMAX + 0.2 and yv > 1 / max(xv, 1e-6) + pad / U and (x - mx) ** 2 + (y - my) ** 2 > (U * (I2 / pi) ** 0.5 + pad) ** 2 and x < W - 190 and y > 190
for _ in range(700):
    x, y = rng.uniform(150, W - 150), rng.uniform(150, Y0)
    if insky(x, y):
        r = rng.choice([4.0, 5.5, 8.0], p=[0.6, 0.3, 0.1])
        dw.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], fill=255)
def wisp(x, y, ln, flip, fill):
    pts = []
    for t in np.linspace(0, 1, 80):
        pts.append((x + flip * ln * t, y + 34 * sin(pi * t) ** 0.7))
    top = [(x + flip * ln * t, y - 46 * sin(pi * t) ** 0.6) for t in np.linspace(0, 1, 80)]
    poly = top + pts[::-1]
    dc.polygon([(a * k, b * k) for a, b in poly], fill=fill); dw.line([(a * k, b * k) for a, b in poly + [poly[0]]], fill=255, width=ww(2.2), joint='curve')
    for t in (0.2, 0.4, 0.6, 0.8):
        cxw = x + flip * ln * t; r0 = 30
        sp = [(cxw + r0 * (1 - 0.8 * q) * cos(2.3 * pi * q * flip + pi), y + r0 * (1 - 0.8 * q) * sin(2.3 * pi * q * flip + pi) * 0.8) for q in np.linspace(0, 1, 40)]
        dw.line([(a * k, b * k) for a, b in sp], fill=255, width=ww(1.8), joint='curve')
for (x, y, ln, fl) in [(mx - rmoon * 1.22, my + rmoon * 0.34, 1150, 1), (mx - rmoon * 0.1, my - rmoon * 0.42, 1250, 1), (mx - rmoon * 0.2, my + rmoon * 0.66, 900, 1)]:
    wisp(x, y, ln, fl, (226, 232, 236))

# ---------------- frame ----------------
B = 96
fm = Image.new('L', col.size, 255); df = ImageDraw.Draw(fm)
df.rectangle([X0 * k, 150 * k, (W - 150) * k, Y0 * k], fill=0)
col.paste((14, 20, 44), mask=fm)
wm = Image.new('L', col.size, 0); ImageDraw.Draw(wm).rectangle([X0 * k, 150 * k, (W - 150) * k, Y0 * k], fill=255)
wire = Image.composite(wire, Image.new('L', col.size, 0), wm); dw = ImageDraw.Draw(wire)
dw.rectangle([X0 * k, 150 * k, (W - 150) * k, Y0 * k], outline=255, width=ww(4.5))
# feet of the frame: one gold stud per 0.1 unit along the bottom and the left edge (the only ruler)
for t in np.arange(0, XMAX + 1e-9, 0.1):
    r = 7 if abs(t - round(t)) > 1e-6 else 13
    dw.ellipse([(px(t) - r) * k, (Y0 + 62 - r) * k, (px(t) + r) * k, (Y0 + 62 + r) * k], fill=255)
for t in np.arange(0, YMAX + 1e-9, 0.1):
    r = 7 if abs(t - round(t)) > 1e-6 else 13
    dw.ellipse([(X0 - 62 - r) * k, (Y0 - U * t - r) * k, (X0 - 62 + r) * k, (Y0 - U * t + r) * k], fill=255)

# ---------------- fire ----------------
Wf, Hf = int(W * S), int(H * S)
yy, xx = np.mgrid[0:Hf, 0:Wf].astype(np.float32); xx /= S; yy /= S
gl = 0.34 * np.exp(-((xx * 0.7 + yy * 0.71 - 1900) ** 2) / (2 * 190 ** 2)) * np.exp(-((xx * -0.71 + yy * 0.7 - 300) ** 2) / (2 * 1500 ** 2))
gl += 0.16 * np.exp(-((xx * 0.7 + yy * 0.71 - 2420) ** 2) / (2 * 60 ** 2)) * np.exp(-((xx * -0.71 + yy * 0.7 - 300) ** 2) / (2 * 1500 ** 2))
en = cl.fire(col, wire, ss=ss, seed=31, gloss=gl, pool=0.22, mottle=0.4)
d_out = np.minimum(np.minimum(xx - 24, W - 24 - xx), np.minimum(yy - 24, H - 24 - yy))
rimw = 22.0
bump = np.sqrt(np.clip(1 - ((d_out - rimw) / rimw) ** 2, 0, 1)) * rimw * S
gcol, _ = cl.gilt(Hf, Wf, None, bump)
rim_m = (np.clip(d_out * S / 1.5, 0, 1) * np.clip((2 * rimw - d_out) * S / 1.5, 0, 1))[..., None]
en = en * (1 - rim_m) + gcol * rim_m
bg = cl.cloth(Hf, Wf, base=(0.16, 0.13, 0.10))
obj = (d_out > 0).astype(np.float32)
sh = ndi.gaussian_filter(np.roll(np.roll(obj, int(22 * S), 0), int(14 * S), 1), 14 * S)
m = np.clip(d_out * S / 1.5, 0, 1)[..., None]
out = en * m + bg * (1 - 0.7 * sh)[..., None] * (1 - m)
cl.save(out, sys.argv[2] if len(sys.argv) > 2 else 'mountain.png')
