"""The Plate That Cannot Have a Mirror.  MO 516565: all 1023 nonzero elements of the field of
even patterns of 11 lights, laid out by discrete logarithm to the four-light generator {0,1,2,4}."""
import sys, json, numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree
from scipy import ndimage as ndi
from math import gcd, pi, cos, sin, sqrt
sys.path.insert(0, 'math')
from lights import mul, rot, is_sym
import cloisonne as cl

S = int(sys.argv[1]) if len(sys.argv) > 1 else 4096      # final size
ss = 2; Z = S * ss; u = Z / 8192.0                       # u = design unit
p, N = 11, 1023; one = ((1 << p) - 1) ^ 1; A = 0b10111
el = [one]
for k in range(1, N): el.append(mul(el[-1], A, p))
assert len(set(el)) == N
wt = lambda a: bin(a).count('1')

# ---------------- palette (enamel) ----------------
GROUND = {0: (22, 44, 120),      # mirror-symmetric: cobalt
          1: (16, 132, 142),     # one hand: turquoise
          2: (128, 36, 86)}      # the other hand: plum
UNLIT = {0: (12, 24, 70), 1: (8, 76, 86), 2: (76, 18, 50)}
LIT = {2: (250, 214, 92), 4: (236, 64, 44), 6: (246, 240, 224), 8: (255, 168, 190), 10: (255, 224, 120)}
ZERO = (8, 12, 30)

cx = cy = Z / 2
Rf = 3420 * u            # field radius
Rb = 3660 * u            # border band outer
Rr = 3790 * u            # gilt rim outer
tau = (sqrt(5) - 1) / 2
beta = 2.6
def centre(b, s):
    r = Rf * sqrt((b + beta) / (93 + beta - 0.35))
    th = 2 * pi * (s + b * tau) / 11 - pi / 2
    return cx + r * cos(th), cy + r * sin(th)

flowers = []     # (x, y, k)
for k in range(N):
    b = k % 93; s = (6 * (k % 11)) % 11
    x, y = centre(b, s); flowers.append((x, y, k))
pts = np.array([(f[0], f[1]) for f in flowers])

# ---------------- cells: Voronoi of the 1023 centres + the zero at the middle ----------------
allpts = np.vstack([pts, [[cx, cy]]])
tree = cKDTree(allpts)
lab = np.empty((Z, Z), np.int32)
xs = np.arange(Z, dtype=np.float32)
for y0 in range(0, Z, 512):
    yy, xx = np.meshgrid(np.arange(y0, min(Z, y0 + 512), dtype=np.float32), xs, indexing='ij')
    _, idx = tree.query(np.stack([xx.ravel(), yy.ravel()], 1), workers=-1)
    lab[y0:y0 + 512] = idx.reshape(yy.shape)
yy, xx = np.mgrid[0:Z, 0:Z].astype(np.float32)
rr = np.hypot(xx - cx, yy - cy); del xx, yy
pal = np.zeros((N + 1, 3), np.uint8)
for k in range(N): pal[k] = GROUND[k % 3]
pal[N] = ZERO
col = pal[lab]
edge = np.zeros((Z, Z), bool)
edge[:, 1:] |= lab[:, 1:] != lab[:, :-1]; edge[1:, :] |= lab[1:, :] != lab[:-1, :]
edge &= rr < Rf
wt_px = max(2, int(round(5.0 * u)))            # wire thickness at ss
edge = ndi.binary_dilation(edge, iterations=max(1, wt_px // 2))
col[rr >= Rf] = (30, 26, 60)
del lab
colim = Image.fromarray(col); wireim = Image.fromarray((edge * 255).astype(np.uint8)); del col, edge
dc = ImageDraw.Draw(colim); dw = ImageDraw.Draw(wireim)

def petal(x, y, ang, r0, r1, wd, fill):
    """a pointed petal from radius r0 to r1 around (x,y) in direction ang"""
    ca, sa = cos(ang), sin(ang); P = []
    n = 9
    for i in range(n + 1):
        t = i / n; r = r0 + (r1 - r0) * t; h = wd * (sin(pi * t ** 0.75)) ** 0.8
        P.append((x + r * ca - h * sa, y + r * sa + h * ca))
    for i in range(n, -1, -1):
        t = i / n; r = r0 + (r1 - r0) * t; h = wd * (sin(pi * t ** 0.75)) ** 0.8
        P.append((x + r * ca + h * sa, y + r * sa - h * ca))
    dc.polygon(P, fill=fill); dw.line(P + [P[0]], fill=255, width=max(2, int(round(3.4 * u))))

def flower(x, y, pat, k, R):
    cls = k % 3 if k is not None else 0
    w = wt(pat)
    for i in range(p):
        ang = 2 * pi * i / p - pi / 2
        on = pat >> i & 1
        fill = LIT[w] if on else (UNLIT[cls] if k is not None else (18, 22, 52))
        petal(x, y, ang, 0.30 * R, R, 0.20 * R, fill)
    r0 = 0.22 * R
    gen = k is not None and gcd(k, N) == 1
    if gen:   # a generator: solid gold eye
        dw.ellipse([x - r0, y - r0, x + r0, y + r0], fill=255)
    else:
        dw.ellipse([x - r0, y - r0, x + r0, y + r0], outline=255, width=max(2, int(round(3.4 * u))))
        dc.ellipse([x - r0, y - r0, x + r0, y + r0], fill=UNLIT[cls] if k is not None else ZERO)

Rfl = 76 * u
for x, y, k in flowers:
    # lamp i of every flower points the same way, so turning the plate by 1/11 = multiplying by x
    flower(x, y, el[k], k, Rfl)
flower(cx, cy, 0, None, 1.25 * Rfl)

# ---------------- border: the 1023 powers in order, one bead each ----------------
W3 = max(2, int(round(6 * u)))
for R in (Rf, Rb):
    dw.ellipse([cx - R, cy - R, cx + R, cy + R], outline=255, width=W3 + 2)
Rm = (Rf + Rb) / 2
for k in range(N):
    a0 = 2 * pi * (k - 0.5) / N - pi / 2; a1 = 2 * pi * (k + 0.5) / N - pi / 2
    w = wt(el[k]); r_in = Rf + 14 * u; r_out = Rb - 14 * u
    # bead length = number of lights (2..10)
    r1 = r_in + (r_out - r_in) * (w / 10.0)
    P = [(cx + r_in * cos(a0), cy + r_in * sin(a0)), (cx + r1 * cos(a0), cy + r1 * sin(a0)),
         (cx + r1 * cos(a1), cy + r1 * sin(a1)), (cx + r_in * cos(a1), cy + r_in * sin(a1))]
    dc.polygon(P, fill=LIT[w] if gcd(k, N) == 1 else tuple(int(0.55 * v) for v in LIT[w]))
for j in range(11):       # eleven wires: where the rim passes a power of x
    a = 2 * pi * (93 * j - 0.5) / N - pi / 2
    dw.line([(cx + Rf * cos(a), cy + Rf * sin(a)), (cx + Rb * cos(a), cy + Rb * sin(a))], fill=255, width=W3)

# ---------------- fire ----------------
yy, xx = np.mgrid[0:S, 0:S].astype(np.float32)
c0 = S / 2; r = np.hypot(xx - c0, yy - c0); f = S / 4096.0
gl = np.exp(-(((xx - 0.30 * S) * 0.8 + (yy - 0.24 * S) * 0.6) ** 2) / (2 * (150 * f) ** 2)
            - (((xx - 0.30 * S) * -0.6 + (yy - 0.24 * S) * 0.8) ** 2) / (2 * (520 * f) ** 2))
gl = gl * 0.9 + 0.22 * np.exp(-(((xx - 0.74 * S)) ** 2 + (yy - 0.80 * S) ** 2) / (2 * (420 * f) ** 2))
en = cl.fire(colim, wireim, ss=ss, seed=11, gloss=gl)
del colim, wireim
rf, rb, rrim = Rf / ss, Rb / ss, Rr / ss
# the border band slopes up to the rim: light it differently on the two sides
slope = np.clip((r - rf) / (rb - rf), 0, 1) * (r < rb)
dirl = -((xx - c0) * -0.55 + (yy - c0) * -0.83) / (r + 1e-6)     # + where the slope faces the light
en *= (1 + 0.22 * dirl * (slope > 0) * np.sin(np.pi * slope) ** 0.5)[..., None]
# gilt rim
bump = np.sqrt(np.clip(1 - ((r - (rb + rrim) / 2) / ((rrim - rb) / 2)) ** 2, 0, 1)) * (rrim - rb) / 2
gcol, _ = cl.gilt(S, S, None, bump)
th = np.arctan2(yy - c0, xx - c0)
gcol = np.clip(gcol * (0.78 + 0.55 * np.abs(np.cos(th - 0.98)) ** 8 + 0.25 * np.abs(np.cos(2 * th + 0.4)) ** 6)[..., None], 0, 1)
rim_m = np.clip((r - rb) / 1.5, 0, 1) * np.clip((rrim - r) / 1.5, 0, 1)
en = en * (1 - rim_m[..., None]) + gcol * rim_m[..., None]
# on the cloth, with a shadow
bg = cl.cloth(S, S)
sh = ndi.gaussian_filter((np.hypot(xx - c0 - 34 * f, yy - c0 - 52 * f) < rrim).astype(np.float32), 30 * f)
sh2 = ndi.gaussian_filter((np.hypot(xx - c0 - 8 * f, yy - c0 - 12 * f) < rrim).astype(np.float32), 6 * f)
bg *= (1 - 0.72 * sh)[..., None] * (1 - 0.5 * sh2)[..., None]
m = np.clip((rrim - r) / 1.5, 0, 1)[..., None]
out = en * m + bg * (1 - m)
cl.save(out, sys.argv[2] if len(sys.argv) > 2 else 'plate.png')
