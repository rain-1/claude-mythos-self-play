"""The Ordinary Islands -- every elliptic curve over F_p as a place on a sea chart.

One vertex per j-invariant of F_p; one ridge per rational 2-isogeny.  Height of a
summit = its level in the 2-isogeny volcano (how many times 2 divides the index of
Z[pi] in the curve's endomorphism ring, counted from the floor).  Longitude = |trace|.
Usage: python3 archipelago.py P SIZE out.png [seed]
"""
import sys, math
import numpy as np
from scipy import ndimage as ndi
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, "math")
from volcano import components

P = int(sys.argv[1]); S = int(sys.argv[2]); OUT = sys.argv[3]
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 7
rng = np.random.default_rng(SEED)
K = S / 4096.0
U = 27.0 * K                    # distance between neighbouring curves
Z0, DZ, SEA = 0.62, 1.0, 0.36   # floor height, height per level, sea level
W = 0.52 * U                    # e-folding width of a ridge flank

comps, T = components(P)


def layout(c):
    """positions (in units of U), heights, edges of one component."""
    rim, adj, level = c["rim"], c["adj"], c["level"]
    n = len(rim)
    pos, sector = {}, {}
    if n == 1:
        pos[rim[0]] = (0.0, 0.0); sector[rim[0]] = (0.0, 2 * math.pi)
        r0 = 0.0
    elif n == 2:
        pos[rim[0]] = (-0.5, 0.0); sector[rim[0]] = (math.pi / 2, 3 * math.pi / 2)
        pos[rim[1]] = (0.5, 0.0); sector[rim[1]] = (-math.pi / 2, math.pi / 2)
        r0 = 0.5
    else:
        order = [rim[0]]; rs = set(rim)
        while len(order) < n:
            nx = [w for w in adj[order[-1]] if w in rs and w not in order]
            if not nx: break
            order.append(nx[0])
        order += [v for v in rim if v not in order]
        r0 = max(n * 1.12 / (2 * math.pi), 0.75)
        for i, v in enumerate(order):
            a = 2 * math.pi * i / n
            pos[v] = (r0 * math.cos(a), r0 * math.sin(a))
            sector[v] = (a - math.pi / n, a + math.pi / n)
    layers = [list(rim)]
    seen = set(rim)
    kids = {}
    while True:
        nxt = []
        for v in layers[-1]:
            ks = [w for w in adj[v] if w not in seen]
            ks = list(dict.fromkeys(ks))
            for w in ks: seen.add(w)
            kids[v] = ks
            nxt += ks
        if not nxt: break
        layers.append(nxt)
    r = r0
    for k in range(1, len(layers)):
        r = max(r + (1.0 if k > 1 or n > 1 else 1.05), 0.74 * len(layers[k]) / (2 * math.pi))
        for v in layers[k - 1]:
            ks = kids[v]
            a0, a1 = sector[v]
            for i, w in enumerate(ks):
                b0 = a0 + (a1 - a0) * i / len(ks); b1 = a0 + (a1 - a0) * (i + 1) / len(ks)
                sector[w] = (b0, b1)
                a = 0.5 * (b0 + b1)
                pos[w] = (r * math.cos(a), r * math.sin(a))
    edges = [(v, w) for v in c["verts"] for w in adj[v] if v < w]
    radius = r + 1.0 if c["n"] > 1 else 0.62
    if c["n"] == 2: radius = 1.25
    return pos, edges, radius


# ---------------------------------------------------------------- placing the islands
M = 0.045 * S                                   # margin inside the neat line
tmax = 2 * math.sqrt(P)
isl = []
for c in comps:
    pos, edges, rad = layout(c)
    isl.append(dict(c=c, pos=pos, edges=edges, rad=rad * U))
isl.sort(key=lambda d: -d["rad"])
placed = []
from scipy import ndimage as _n
_g = np.random.default_rng(SEED + 100).standard_normal((9, 9))
chan = _n.zoom(_g, 64 / 9, order=3)
chan = (chan - chan.mean()) / chan.std()
cell = 64 * K
grid = {}


def free(x, y, r):
    gx, gy = int(x // cell), int(y // cell)
    span = int((r + 9 * U) // cell) + 1
    for i in range(gx - span, gx + span + 1):
        for j in range(gy - span, gy + span + 1):
            for (px, py, pr) in grid.get((i, j), ()):
                gap = 0.28 * U if (r < U or pr < U) else 0.7 * U
                if (px - x) ** 2 + (py - y) ** 2 < (pr + r + gap) ** 2:
                    return False
    return True


for d in isl:
    r = d["rad"]
    tx = M + r + (S - 2 * M - 2 * r) * (d["c"]["t"] / tmax)
    ok = False
    for k in range(4000):
        sig = (10 + 0.25 * k) * K
        x = tx + rng.normal(0, sig)
        y = rng.uniform(M + r, S - M - r)
        if x < M + r or x > S - M - r: continue
        if d['rad'] < 5 * U and k < 2500 and chan[min(63, int(y / S * 64)), min(63, int(x / S * 64))] < -0.35: continue
        if free(x, y, r):
            ok = True; break
    if not ok: print("could not place", d["c"]["n"])
    d["x"], d["y"], d["rot"] = x, y, rng.uniform(0, 2 * math.pi)
    grid.setdefault((int(x // cell), int(y // cell)), []).append((x, y, r))
print("placed", len(isl), "islands")

# ---------------------------------------------------------------- the height field
H = np.zeros((S, S), np.float32)
ssmask = np.zeros((S, S), np.float32)
nodes = []                                   # (x, y, z, j, comp) for labels
yy_full, xx_full = np.mgrid[0:S, 0:S]


def stamp(ax, ay, za, bx, by, zb, mark=None):
    w = W * (0.72 + 0.36 * max(za, zb)) * (math.log(max(za, zb) / (SEA * 0.5)) + 0.3)
    x0 = int(max(0, min(ax, bx) - w)); x1 = int(min(S, max(ax, bx) + w + 1))
    y0 = int(max(0, min(ay, by) - w)); y1 = int(min(S, max(ay, by) + w + 1))
    if x1 <= x0 or y1 <= y0: return
    X = xx_full[y0:y1, x0:x1].astype(np.float32); Y = yy_full[y0:y1, x0:x1].astype(np.float32)
    dx, dy = bx - ax, by - ay
    L2 = dx * dx + dy * dy
    t = np.clip(((X - ax) * dx + (Y - ay) * dy) / L2, 0, 1) if L2 > 0 else np.zeros_like(X)
    d = np.hypot(X - ax - t * dx, Y - ay - t * dy)
    z = (za + (zb - za) * t)
    v = z * np.exp(-d / (W * (0.72 + 0.36 * z)))
    np.maximum(H[y0:y1, x0:x1], v, out=H[y0:y1, x0:x1])
    if mark is not None:
        np.maximum(mark[y0:y1, x0:x1], (v > SEA * 0.8), out=mark[y0:y1, x0:x1])


for d in isl:
    c = d["c"]
    cr, sr = math.cos(d["rot"]), math.sin(d["rot"])
    xy = {}
    for v, (px, py) in d["pos"].items():
        jx, jy = rng.normal(0, 0.10, 2) if c["n"] > 1 else (0, 0)
        px, py = px + jx, py + jy
        xy[v] = (d["x"] + U * (cr * px - sr * py), d["y"] + U * (sr * px + cr * py))
    zz = {v: (Z0 + DZ * c["level"][v]) * (0.80 if c["n"] == 1 else 1.0) * rng.uniform(0.93, 1.07) for v in c["verts"]}
    mark = ssmask if c["ss"] else None
    for v in c["verts"]:
        stamp(*xy[v], zz[v], *xy[v], zz[v], mark)
        nodes.append((xy[v][0], xy[v][1], zz[v], v, c))
    for (a, b) in d["edges"]:
        stamp(*xy[a], zz[a], *xy[b], zz[b], mark)
    d["xy"] = xy

# erosion texture: warp the plan, then roughen in proportion to height
def fbm(shape, base, octaves, seed, persistence=0.55):
    r = np.random.default_rng(seed); out = np.zeros(shape, np.float32); amp = 1.0; tot = 0
    for o in range(octaves):
        n = max(2, int(shape[0] / (base / 2 ** o)))
        g = r.standard_normal((n + 3, n + 3)).astype(np.float32)
        out += amp * ndi.zoom(g, shape[0] / n, order=3)[:shape[0], :shape[1]]
        tot += amp; amp *= persistence
    return out / tot

wx = fbm((S, S), 60 * K, 3, 11) * 5.0 * K
wy = fbm((S, S), 60 * K, 3, 12) * 5.0 * K
H = ndi.map_coordinates(H, [yy_full + wy, xx_full + wx], order=1, mode="nearest")
ssmask = ndi.map_coordinates(ssmask, [yy_full + wy, xx_full + wx], order=1, mode="nearest")
rough = fbm((S, S), 22 * K, 5, 13, 0.6)
H = H * (1 + 0.16 * rough) + 0.05 * rough
H = ndi.gaussian_filter(H, 0.8 * K)
land = H > SEA
E = np.clip(H - SEA, 0, None)                 # elevation above the sea
print("land fraction %.3f  max elevation %.2f" % (land.mean(), E.max()))

# ---------------------------------------------------------------- painting the map
def ramp(v, stops):
    xs = np.array([s[0] for s in stops]); cols = np.array([s[1] for s in stops], np.float32) / 255
    return np.stack([np.interp(v, xs, cols[:, k]) for k in range(3)], -1).astype(np.float32)

hyps = [(0.00, (226, 226, 170)), (0.08, (178, 208, 130)), (0.40, (120, 176, 108)), (0.85, (190, 204, 124)),
        (1.35, (236, 212, 138)), (1.9, (222, 168, 110)), (2.5, (184, 134, 112)), (3.0, (168, 150, 150)),
        (3.4, (226, 224, 226)), (3.8, (255, 255, 255))]
col = ramp(E, hyps)
coral = ramp(E, [(0, (250, 232, 196)), (0.3, (244, 196, 150)), (0.9, (226, 132, 112)), (1.6, (188, 84, 84))])
m = np.clip(ndi.gaussian_filter(ssmask, 1.5 * K), 0, 1)[..., None]
col = col * (1 - m) + coral * m

# sea: depth from distance to the shore, plus slow currents
dist = ndi.distance_transform_edt(~land).astype(np.float32) / K
cur = fbm((S, S), 900 * K, 4, 21)
shelf = np.maximum(ndi.gaussian_filter(np.clip(E, 0, 3), 34 * K) * 2.6, ndi.gaussian_filter(land.astype(np.float32), 7 * K) * 0.75)
depth = 1.0 - np.clip(shelf, 0, 1) ** 0.7 + 0.16 * cur
sea = ramp(depth, [(0.0, (190, 236, 224)), (0.25, (140, 216, 220)), (0.5, (86, 178, 210)), (0.75, (50, 132, 190)),
                   (0.95, (32, 98, 166)), (1.2, (22, 70, 136))])
ripple = fbm((S, S), 9 * K, 2, 22)
sea *= (1 + 0.035 * ripple)[..., None]

# relief shading (light from the north-west, Imhof style: lit slopes warm, shaded slopes violet)
gy, gx = np.gradient(ndi.gaussian_filter(H, 0.7 * K) * (14.0 * K))
gy /= K; gx /= K
nz = 1 / np.sqrt(gx * gx + gy * gy + 1)
lx, ly, lz = -0.52, -0.62, 0.59
sh = (-gx * lx - gy * ly + lz) * nz
sh = np.clip((sh - lz) / (1 - lz), -1.6, 1.0)          # 0 on flat ground
lit = np.clip(sh, 0, 1)[..., None]; dark = np.clip(-sh, 0, 1.6)[..., None]
warm = np.array([1.0, 0.97, 0.80], np.float32); cool = np.array([0.36, 0.34, 0.56], np.float32)
landcol = col * (1 + 0.42 * lit * warm) * (1 - 0.48 * dark) + 0.30 * dark * cool * col
landcol = np.clip(landcol, 0, 1)

# contour lines every half level, index contours every level
def contour(field, step, width):
    f = field / step
    fr = np.abs(f - np.round(f))
    g = np.hypot(*np.gradient(f)) + 1e-6
    return np.clip(width - fr / g, 0, 1)

cl = np.maximum(0.45 * contour(E, 0.25, 0.75), 0.75 * contour(E, 1.0, 1.0)) * (E > 0.07)
ink = np.array([0.42, 0.25, 0.16], np.float32)
landcol = landcol * (1 - 0.5 * cl[..., None]) + ink * 0.5 * cl[..., None]

a = np.clip((H - SEA) / (0.012) + 0.5, 0, 1)[..., None]          # anti-aliased coast
img = sea * (1 - a) + landcol * a
# surf: a pale line just off the coast, and a dark coastline
surf = np.exp(-((dist - 2.0) / 1.3) ** 2) * (~land) * 0.7
img = img * (1 - 0.55 * surf[..., None]) + 0.55 * surf[..., None] * np.array([0.95, 1.0, 0.98], np.float32)
coast = np.clip(1.2 - np.abs(H - SEA) / (np.hypot(*np.gradient(H)) + 1e-6), 0, 1)
img = img * (1 - 0.75 * coast[..., None]) + 0.75 * coast[..., None] * np.array([0.13, 0.25, 0.36], np.float32)
# crater lakes are part of the land surface: nothing to do -- the bowls are real

for t in range(10, int(tmax) + 1, 10):
    xm = int(M + (S - 2 * M) * (t / tmax))
    w_ = max(1, int(1.5 * K))
    img[:, xm:xm + w_] = img[:, xm:xm + w_] * 0.86 + 0.14
# paper grain
grain = np.random.default_rng(5).normal(0, 0.012, (S, S, 1)).astype(np.float32)
img = np.clip(img + grain, 0, 1)
im = Image.fromarray((img * 255).astype(np.uint8))
dr = ImageDraw.Draw(im)

def font(name, px):
    return ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSerif-%s.ttf" % name, max(6, int(px)))

# spot heights: the j-invariant at every summit of the larger islands
f_s = font("Italic", 15 * K)
for (x, y, z, j, c) in nodes:
    if c["depth"] >= 2 and j in c["rim"]:
        dr.ellipse([x - 2.2 * K, y - 2.2 * K, x + 2.2 * K, y + 2.2 * K], fill=(40, 26, 20))
        dr.text((x + 5 * K, y - 8 * K), str(j), font=f_s, fill=(40, 26, 20), stroke_width=max(1, int(1.2 * K)), stroke_fill=(250, 246, 226))
# neat line and the scale of traces
b0 = 0.022 * S; b1 = S - b0
paper = (247, 242, 226)
dr.rectangle([0, 0, S, b0], fill=paper); dr.rectangle([0, b1, S, S], fill=paper)
dr.rectangle([0, 0, b0, S], fill=paper); dr.rectangle([b1, 0, S, S], fill=paper)
dr.rectangle([b0, b0, b1, b1], outline=(40, 30, 26), width=max(1, int(3 * K)))
f_t = font("Regular", 20 * K)
rmax = max(d["rad"] for d in isl)
for t in range(0, int(tmax) + 1):
    x = M + (S - 2 * M) * (t / tmax)
    ln = (14 if t % 10 == 0 else 7) * K
    for yb, sgn in ((b1, 1), (b0, -1)):
        dr.line([x, yb, x, yb - sgn * ln], fill=(40, 30, 26), width=max(1, int(2 * K)))
    if t % 10 == 0:
        dr.text((x, b1 + 0.011 * S), str(t), font=f_t, fill=(40, 30, 26), anchor="mm")
f_c = font("Italic", 22 * K)
dr.text((S - M, b0 * 0.5), "trace of Frobenius, |t|  →  2√p", font=f_c, fill=(40, 30, 26), anchor="rm")
dr.text((M, b0 * 0.5), "The Ordinary Islands  ·  every curve over F%d, joined by its 2-isogenies" % P, font=f_c, fill=(40, 30, 26), anchor="lm")
im.save(OUT)
print("saved", OUT)
