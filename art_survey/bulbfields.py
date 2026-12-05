"""Planted by the Sieve -- the quadratic sieve for N = 3329 x 3881 as bulb fields from the air.

Columns:  x = 0 .. 383, standing for the number Q(x) = (3595 + x)^2 - N.
Bands:    one per prime p of the factor base, north to south, band depth proportional to log p.
A bed is in flower exactly when p divides Q(x)  (two beds in every p: the sieve's two roots).
The wood at the south end of a column is as deep as log of what is left of Q(x) once the
factor-base primes are taken out.  Where nothing is left there is no wood: a landing, and a
barge carrying one crate per prime factor.  Red-flagged barges multiply to a perfect square.
Usage: python3 bulbfields.py SIZE out.png
"""
import sys, math, itertools
import numpy as np
from scipy import ndimage as ndi
from PIL import Image, ImageDraw
from sympy import primerange

S = int(sys.argv[1]); OUT = sys.argv[2]
K = S / 4096.0
P1, P2 = 3329, 12289
N = P1 * P2
NC, BND = 384, int(sys.argv[3]) if len(sys.argv) > 3 else 110
m0 = math.isqrt(N) + 1
fb = [p for p in primerange(2, BND) if p == 2 or pow(N, (p - 1) // 2, p) == 1]
Q = [(m0 + x) ** 2 - N for x in range(NC)]
expo = np.zeros((NC, len(fb)), int)
cof = []
for x in range(NC):
    r = Q[x]
    for k, p in enumerate(fb):
        while r % p == 0:
            r //= p; expo[x, k] += 1
    cof.append(r)
smooth = [x for x in range(NC) if cof[x] == 1]

# ---- linear algebra over GF(2): the smallest set of smooth columns whose product is a square
best = None
for size in range(1, 6):
    for sub in itertools.combinations(smooth, size):
        e = expo[list(sub)].sum(0)
        if (e % 2).any(): continue
        X = 1
        for x in sub: X = X * (m0 + x) % N
        Y = 1
        for k, p in enumerate(fb): Y = Y * pow(p, int(e[k]) // 2, N) % N
        g = math.gcd(X - Y, N)
        if 1 < g < N:
            best = (sub, X, Y, g); break
    if best: break
print("N =", N, " m0 =", m0, " factor base", fb)
print(len(smooth), "smooth columns:", smooth)
print("square:", best[0], " X =", best[1], " Y =", best[2], " gcd(X-Y, N) =", best[3])
for x in best[0]:
    print("   x=%d  %d^2 - N = %d = %s" % (x, m0 + x, Q[x], " * ".join("%d^%d" % (p, e) for p, e in zip(fb, expo[x]) if e)))
dep = set(best[0])

# ---- geometry
rng = np.random.default_rng(12)
CW = 10 * K                                   # one column
X0 = (S - NC * CW) / 2
logs = [math.log(p) for p in fb]
DITCH = 9 * K
TOP = 150 * K
UNIT = 51.0 * K                               # pixels per unit of log
ys = []; y = TOP
for L in logs:
    ys.append((y, y + L * UNIT)); y += L * UNIT + DITCH
YW = y + 4 * K                                # top of the woods
WU = 24.0 * K
YC = YW + 15.2 * WU                           # canal
CANAL = 250 * K

yy, xx = np.mgrid[0:S, 0:S].astype(np.float32)

def fbm(seed, base, octaves=5, pers=0.55):
    r = np.random.default_rng(seed); out = np.zeros((S, S), np.float32); amp = 1.0; tot = 0
    for o in range(octaves):
        n = max(2, int(S / (base * K / 2 ** o)))
        if n > S: break
        g = r.standard_normal((n + 3, n + 3)).astype(np.float32)
        out += amp * ndi.zoom(g, S / n, order=1 if n > 600 else 3)[:S, :S]; tot += amp; amp *= pers
    return out / tot

big = fbm(1, 900, 4); mid = fbm(2, 60, 4); fine = np.random.default_rng(3).random((S, S)).astype(np.float32)
img = np.zeros((S, S, 3), np.float32)
# pasture around everything
img[:] = np.array([0.42, 0.58, 0.30]) * (1 + 0.10 * mid[..., None] + 0.06 * (fine[..., None] - 0.5))

TULIP = [(226, 38, 44), (252, 196, 28), (244, 92, 150), (238, 112, 30), (148, 62, 170), (255, 150, 170),
         (198, 24, 82), (250, 226, 90), (182, 122, 214), (240, 70, 60), (214, 44, 130), (255, 174, 60),
         (120, 44, 140), (236, 58, 96), (255, 210, 120), (176, 20, 40), (255, 128, 96)]
# every bed is planted: its variety is the residue Q(x) mod p; residue 0 is the white bed
RES = np.array([(198, 24, 60), (232, 44, 44), (244, 108, 32), (252, 178, 30), (250, 222, 70), (255, 150, 150),
                (240, 84, 150), (206, 50, 150), (150, 62, 170), (104, 50, 140)], np.float32) / 255
Qarr = np.array([q for q in Q], dtype=object)
colx = ((xx - X0) / CW)
ci = np.floor(colx).astype(int)
fx = colx - ci                                  # position across the bed
inside = (ci >= 0) & (ci < NC)
cic = np.clip(ci, 0, NC - 1)
rows = 0.5 + 0.5 * np.cos(2 * np.pi * (fx * 2 + 0.5))          # two planting rows per bed
track = (fx < 0.09) | (fx > 0.91)
cellnoise = np.random.default_rng(4).random((len(fb), NC)).astype(np.float32)

for k, p in enumerate(fb):
    y0, y1 = ys[k]
    band = (yy >= y0) & (yy < y1) & inside
    hit = (expo[:, k] > 0)[cic] & band
    dbl = (expo[:, k] > 1)[cic] & band
    cn = cellnoise[k][cic]
    # foliage beds
    # flowering beds: speckle of flower heads over leaves
    resid = np.array([int(q % p) for q in Q])
    vari = RES[((resid * len(RES)) // p) % len(RES)]            # (NC, 3)
    head = (fine < (0.78 + 0.12 * rows)).astype(np.float32)[..., None]
    leaf = np.array([0.20, 0.42, 0.18])
    fol = vari[cic] * (0.82 + 0.18 * rows[..., None]) * (0.90 + 0.18 * cn[..., None]) * head + leaf * (1 - head)
    flo = np.array([0.99, 0.98, 0.95]) * (0.90 + 0.10 * rows[..., None]) * (0.6 + 0.4 * head) + leaf * 0.4 * (1 - head)
    # p^2 | Q(x): the bed is planted twice as thick and edged in white
    edge = dbl & ((fx < 0.2) | (fx > 0.8))
    flo = np.where(edge[..., None], np.array([0.30, 0.62, 0.90]), flo)
    c = np.where(hit[..., None], flo, fol)
    earth = np.array([0.40, 0.31, 0.22]) * (0.9 + 0.2 * fine[..., None])
    c = np.where(track[..., None], earth * 0.5 + c * 0.5, c)
    # a flowering bed stands a little taller: thin shadow on its east side
    east = hit & (fx > 0.86)
    c = np.where(east[..., None], c * 0.62, c)
    img = np.where(band[..., None], c, img)
    # ditch south of the band
    d = (yy >= y1) & (yy < y1 + DITCH) & (xx > X0 - 14 * K) & (xx < X0 + NC * CW + 14 * K)
    w = np.array([0.20, 0.36, 0.46]) * (0.9 + 0.2 * mid[..., None])
    core = np.abs(yy - (y1 + DITCH / 2)) < DITCH * 0.28
    img = np.where(d[..., None], np.where(core[..., None], w, np.array([0.36, 0.50, 0.26])), img)

# ---- canal
can = (yy >= YC) & (yy < YC + CANAL)
t = ((yy - YC) / CANAL)[..., None]
water = np.array([0.22, 0.42, 0.58]) * (1 - t) + np.array([0.30, 0.52, 0.66]) * t
rip = np.sin(yy / (2.3 * K) + 4 * mid * 3 + xx / (40 * K))
water = water * (1 + 0.05 * rip[..., None] + 0.10 * big[..., None])
img = np.where(can[..., None], water, img)
# dike road south of the canal
road = (yy >= YC + CANAL + 26 * K) & (yy < YC + CANAL + 44 * K)
img = np.where(road[..., None], np.array([0.80, 0.76, 0.66]) * (0.95 + 0.1 * fine[..., None]), img)

# cloud shadows and a slow change of light over the whole polder
cl = fbm(7, 1300, 5, 0.5); cl = (cl - cl.mean()) / cl.std()
shade = 1.0 - 0.20 * np.clip((cl - 0.5) * 1.6, 0, 1)
img *= (shade * (1 + 0.05 * big))[..., None]

if OUT == "-": sys.exit()
im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
dr = ImageDraw.Draw(im, "RGBA")

# ---- the woods: as deep as log(cofactor)
trees = []
for x in range(NC):
    if cof[x] == 1: continue
    depth = math.log(cof[x]) * WU
    n = int(depth / (2.6 * K) * 1.6)
    for _ in range(n):
        tx = X0 + (x + rng.uniform(0.02, 0.98)) * CW
        ty = YC - 6 * K - rng.uniform(0, 1) * depth
        trees.append((ty, tx, rng.uniform(3.2, 5.6) * K, rng.random()))
trees.sort()
for ty, tx, r, q in trees:
    dr.ellipse([tx - r + 2.2 * K, ty - r + 2.6 * K, tx + r + 2.2 * K, ty + r + 2.6 * K], fill=(18, 40, 26, 110))
for ty, tx, r, q in trees:
    g = int(74 + 60 * q)
    dr.ellipse([tx - r, ty - r, tx + r, ty + r], fill=(int(28 + 34 * q), g, int(34 + 16 * q), 255))
    dr.ellipse([tx - r * 0.75, ty - r * 0.8, tx + r * 0.15, ty + r * 0.1], fill=(int(60 + 50 * q), min(255, g + 44), int(50 + 20 * q), 255))

# ---- the barges: one crate per prime factor, multiplicity counted
for x in smooth:
    cx = X0 + (x + 0.5) * CW
    crates = [k for k in range(len(fb)) for _ in range(expo[x, k])]
    cs = 11.0 * K
    L = len(crates) * cs + 14 * K
    y0 = YC + 5 * K
    hw = 5.4 * K
    hull = (120, 30, 26) if x in dep else (58, 44, 36)
    dr.polygon([(cx - hw + 3 * K, y0 + 3 * K), (cx + hw + 3 * K, y0 + 3 * K), (cx + hw + 3 * K, y0 + L - 5 * K + 3 * K), (cx + 3 * K, y0 + L + 3 * K), (cx - hw + 3 * K, y0 + L - 5 * K + 3 * K)], fill=(10, 30, 50, 90))
    dr.polygon([(cx - hw, y0), (cx + hw, y0), (cx + hw, y0 + L - 5 * K), (cx, y0 + L), (cx - hw, y0 + L - 5 * K)], fill=hull + (255,))
    for i, k in enumerate(crates):
        yb = y0 + 3 * K + i * cs
        dr.rectangle([cx - hw + 1.4 * K, yb, cx + hw - 1.4 * K, yb + cs - 1.6 * K], fill=TULIP[k % len(TULIP)] + (255,))
    # landing stage
    dr.rectangle([cx - hw, YC - 5 * K, cx + hw, YC + 1 * K], fill=(214, 204, 180, 255))
    if x in dep:
        dr.line([cx, y0 + L, cx, y0 + L + 16 * K], fill=(240, 240, 235, 255), width=max(1, int(1.5 * K)))
        dr.polygon([(cx, y0 + L + 6 * K), (cx + 10 * K, y0 + L + 10 * K), (cx, y0 + L + 15 * K)], fill=(230, 30, 34, 255))

a = np.asarray(im.convert("RGB")).astype(np.float32) / 255
# lens: a little softness and vignette, as from a survey aircraft
a = ndi.gaussian_filter(a, [0.55 * K, 0.55 * K, 0])
r2 = ((xx - S / 2) ** 2 + (yy - S / 2) ** 2) / (S / 2) ** 2
a *= (1 - 0.07 * r2)[..., None]
Image.fromarray((np.clip(a, 0, 1) * 255).astype(np.uint8)).save(OUT)
print("saved", OUT, " band tops:", [int(v[0]) for v in ys], " canal at", int(YC), "to", int(YC + CANAL))
