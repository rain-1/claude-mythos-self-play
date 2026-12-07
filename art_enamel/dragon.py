"""The Dragon Whose Back Is the Orbit of Two.  MO 518409 (R. Graham): is the orbit of 2 under
x -> x - 1/x bounded?  One band of the body = one step; the fin over that band has height |x_n|,
on the left of the spine when x_n > 0, on the right when x_n < 0.  The pearl is 0."""
import sys, json, numpy as np
from PIL import Image, ImageDraw
from scipy import interpolate, ndimage as ndi
from math import pi, cos, sin, sqrt, log
import cloisonne as cl

W, H = 4096, 2731
S = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
ss = 2; k = S * ss                      # design px -> drawing px
orb = np.array(json.load(open('math/orbit_first_1600.json'))['orbit'][:1506])   # x_0 .. x_1505
NS = len(orb)

# ---------------- spine ----------------
CP = np.array([(300, 2330), (800, 2190), (1500, 2240), (2300, 2220), (3000, 2190), (3480, 1980), (3450, 1600), (2950, 1330), (2200, 1300), (1400, 1400), (760, 1250), (430, 860), (700, 480), (1300, 360), (2000, 470), (2700, 520), (3050, 420), (3340, 570), (3420, 900)], float)
tck, _ = interpolate.splprep(CP.T, s=0, k=3)
uu = np.linspace(0, 1, 6000); P = np.array(interpolate.splev(uu, tck)).T
seg = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; L = seg[-1]
HEAD = 380.0                                        # px of path kept for the head
sq = np.linspace(0, L - HEAD, NS + 1)               # band n occupies [sq[n], sq[n+1]]
def at(s):
    u = np.interp(s, seg, uu); x, y = interpolate.splev(u, tck); dx, dy = interpolate.splev(u, tck, der=1)
    n = np.hypot(dx, dy); return np.array([x, y]).T, np.array([dx / n, dy / n]).T
pos, tan = at(sq); nor = np.stack([tan[:, 1], -tan[:, 0]], 1)      # nor = left of travel (screen y down)
frac = sq / (L - HEAD)
hw = 26 + 62 * np.sin(np.pi * np.clip(frac * 0.86 + 0.04, 0, 1)) ** 0.7 * (0.55 + 0.45 * frac)   # half width
hw[:40] *= np.linspace(0.25, 1, 40)
HS = 11.0                                            # px per unit of x
print('spine length', L, 'px/step', (L - HEAD) / NS)

def ramp(a):
    stops = [(0.0, (252, 248, 232)), (0.5, (250, 222, 110)), (1.5, (246, 160, 52)), (5, (226, 62, 36)), (14, (160, 22, 40)), (34, (84, 12, 44))]
    t = log(1 + a)
    for (a0, c0), (a1, c1) in zip(stops, stops[1:]):
        if a <= a1:
            f = (t - log(1 + a0)) / (log(1 + a1) - log(1 + a0))
            return tuple(int(c0[i] + (c1[i] - c0[i]) * f) for i in range(3))
    return stops[-1][1]

GROUND = (206, 224, 208)
col = Image.new('RGB', (int(W * k), int(H * k)), GROUND); wire = Image.new('L', col.size, 0)
dc = ImageDraw.Draw(col); dw = ImageDraw.Draw(wire)
T = lambda pts: [(float(x) * k, float(y) * k) for x, y in pts]
ww = lambda w: max(2, int(round(w * k)))

# ---------------- ground: cloud scrolls (ornament, not data; they hold the enamel) ----------------
rng = np.random.default_rng(5)
def scroll(x, y, r, a0, turn):
    pts = []
    for i in range(60):
        t = i / 59; rr = r * (1 - 0.86 * t); a = a0 + turn * 2.6 * pi * t
        pts.append((x + rr * cos(a) + r * 0.0, y + rr * sin(a)))
    return pts
clouds = []
PIT = 92.0
for j, y in enumerate(np.arange(150, H - 130, PIT * 0.866)):
    for x in np.arange(150 + (j % 2) * PIT / 2, W - 130, PIT):
        clouds.append((x + rng.uniform(-9, 9), y + rng.uniform(-9, 9), rng.uniform(33, 41)))

# ---------------- fins ----------------
s = np.sign(orb); cuts = np.flatnonzero(np.diff(s) != 0) + 1
runs = np.split(np.arange(NS), cuts)
FIN = {1: [(34, 150, 170), (20, 92, 150)], -1: [(70, 150, 96), (26, 104, 84)]}
finpolys = []
for r in runs:
    sg = int(s[r[0]]); a, b = r[0], r[-1] + 1
    side = nor * sg
    base = [pos[i] + side[i] * hw[i] * 0.92 for i in range(a, b + 1)]
    # the orbit itself: height |x_n| over the middle of band n
    mid = [(pos[i] + pos[i + 1]) / 2 + (side[i] + side[i + 1]) / 2 * ((hw[i] + hw[i + 1]) / 2 + HS * abs(orb[i])) for i in range(a, b)]
    poly = [base[0]] + mid + [base[-1]] + base[::-1]
    finpolys.append((r, sg, base, mid, poly))

body_poly = [tuple(pos[i] + nor[i] * hw[i]) for i in range(NS + 1)] + [tuple(pos[i] - nor[i] * hw[i]) for i in range(NS, -1, -1)]

# keep-out mask for the scrolls
keep = Image.new('L', (W // 4, H // 4), 0); dk = ImageDraw.Draw(keep)
q = lambda pts: [(float(x) / 4, float(y) / 4) for x, y in pts]
dk.polygon(q(body_poly), fill=255)
for r, sg, base, mid, poly in finpolys: dk.polygon(q(poly), fill=255)
hp0, ht0 = at(np.array([L - HEAD])); hp0 = hp0[0]; ht0 = ht0[0]
hc = hp0 + ht0 * HEAD * 0.45; hr = HEAD * 0.95
dk.ellipse([(hc[0] - hr) / 4, (hc[1] - hr) / 4, (hc[0] + hr) / 4, (hc[1] + hr) / 4], fill=255)
pc0 = hp0 + ht0 * (HEAD + 100); pr0 = 250
dk.ellipse([(pc0[0] - pr0) / 4, (pc0[1] - pr0) / 4, (pc0[0] + pr0) / 4, (pc0[1] + pr0) / 4], fill=255)
dk.ellipse([(pos[0][0] - 230) / 4, (pos[0][1] - 150) / 4, (pos[0][0] + 60) / 4, (pos[0][1] + 150) / 4], fill=255)
keep = ndi.binary_dilation(np.asarray(keep) > 0, iterations=5)
for x, y, r in clouds:
    if keep[int(y / 4), int(x / 4)] or keep[int((y - r) / 4), int(x / 4)] or keep[int((y + r) / 4), int(x / 4)] or keep[int(y / 4), int((x - r) / 4)] or keep[int(y / 4), int((x + r) / 4)]: continue
    a0 = rng.uniform(0, 2 * pi); turn = rng.choice([-1, 1])
    dc.ellipse([(x - r) * k, (y - r) * k, (x + r) * k, (y + r) * k], fill=(216, 232, 214) if rng.random() < 0.5 else (196, 218, 204))
    pts = scroll(x, y, r, a0, turn)
    dw.line(T(pts + [(x + r * cos(a0 + t), y + r * sin(a0 + t)) for t in np.linspace(0, 2 * pi, 50)]), fill=255, width=ww(2.2), joint='curve')

for r, sg, base, mid, poly in finpolys:
    amax = float(np.abs(orb[r]).max())
    f = min(1, log(1 + amax) / log(34)); c0, c1 = FIN[sg]
    fill = tuple(int(c0[i] + (c1[i] - c0[i]) * f) for i in range(3))
    dc.polygon(T(poly), fill=fill)
    # rays: one every 8 steps on the long fins, lighter membrane between alternate rays
    if len(r) >= 12:
        st = 8
        for j in range(0, len(r) - 1, st):
            if (j // st) % 2 == 0:
                jj = min(j + st, len(r) - 1)
                quad = [base[j]] + mid[j:jj] + [base[jj]] + base[j:jj + 1][::-1]
                dc.polygon(T(quad), fill=tuple(min(255, int(v * 1.18 + 14)) for v in fill))
        for j in range(0, len(r), st):
            dw.line(T([base[j], mid[min(j, len(mid) - 1)]]), fill=255, width=ww(1.7))
    dw.line(T(poly + [poly[0]]), fill=255, width=ww(2.3), joint='curve')

# ---------------- body: one band per step ----------------
for n in range(NS):
    quad = [pos[n] + nor[n] * hw[n], pos[n + 1] + nor[n + 1] * hw[n + 1], pos[n + 1] - nor[n + 1] * hw[n + 1], pos[n] - nor[n] * hw[n]]
    c = ramp(abs(orb[n])); dc.polygon(T(quad), fill=c if n % 2 else tuple(int(v * 0.86) for v in c))
# belly stripe + spine wires
dw.line(T(body_poly + [body_poly[0]]), fill=255, width=ww(2.8), joint='curve')
dw.line(T([tuple(p) for p in pos]), fill=255, width=ww(1.8), joint='curve')
for n in cuts:      # a gold ring where the sign changes
    dw.line(T([pos[n] + nor[n] * hw[n], pos[n] - nor[n] * hw[n]]), fill=255, width=ww(2.6))

# tail tuft (ornament)
tp, tt = pos[0], tan[0]; tn = nor[0]
for j, (sp_, ln) in enumerate([(-0.5, 150), (0.0, 210), (0.5, 150)]):
    d = -tt * cos(sp_) + tn * sin(sp_); e = np.array([-d[1], d[0]])
    fl = [tuple(tp + e * 9), tuple(tp + d * ln * 0.5 + e * 30), tuple(tp + d * ln), tuple(tp + d * ln * 0.55 - e * 22), tuple(tp - e * 9)]
    dc.polygon(T(fl), fill=(246, 160, 52) if j != 1 else (236, 64, 44)); dw.line(T(fl + [fl[0]]), fill=255, width=ww(2.0), joint='curve')
# ---------------- head ----------------
hp, ht = at(np.array([L - HEAD])); hp = hp[0]; ht = ht[0]; hn = np.array([ht[1], -ht[0]]); a = HEAD / 3.98
loc = lambda u, v: tuple(hp + ht * u * a + hn * v * a)
half = [(0, 1.0), (0.5, 1.32), (1.2, 1.38), (1.9, 1.05), (2.5, 0.78), (3.0, 0.74), (3.45, 0.86), (3.8, 0.62), (3.95, 0.25), (3.98, 0)]
def smooth(pts, n=120):
    pts = np.array(pts, float); t, _ = interpolate.splprep(pts.T, s=0, k=3); return [tuple(p) for p in np.array(interpolate.splev(np.linspace(0, 1, n), t)).T]
outline = smooth([loc(u, v) for u, v in half] + [loc(u, -v) for u, v in half[-2::-1]])
HEADC = (232, 74, 40)
for sgn in (1, -1):   # horns and mane behind the skull
    horn = smooth([loc(0.5, sgn * 0.75), loc(-0.6, sgn * 1.25), loc(-1.9, sgn * 1.35), loc(-3.0, sgn * 1.9), loc(-2.0, sgn * 1.75), loc(-0.7, sgn * 1.6), loc(0.9, sgn * 1.1)], 60)
    dc.polygon(T(horn), fill=(246, 236, 200)); dw.line(T(horn + [horn[0]]), fill=255, width=ww(2.3), joint='curve')
    for j, (u0, ln) in enumerate([(0.2, 1.5), (0.75, 1.9), (1.3, 1.6)]):   # mane flames
        fl = smooth([loc(u0, sgn * 1.2), loc(u0 - 0.5, sgn * (1.5 + 0.4 * ln)), loc(u0 - 1.2 - 0.3 * j, sgn * (1.6 + ln)), loc(u0 - 0.1, sgn * (1.75 + 0.3 * ln)), loc(u0 + 0.45, sgn * 1.2)], 50)
        dc.polygon(T(fl), fill=(34, 150, 170) if sgn > 0 else (70, 150, 96)); dw.line(T(fl + [fl[0]]), fill=255, width=ww(2.0), joint='curve')
    wh = smooth([loc(3.5, sgn * 0.8), loc(4.3, sgn * 1.8), loc(3.9, sgn * 3.1), loc(2.7, sgn * 3.7), loc(1.9, sgn * 3.2), loc(2.1, sgn * 2.6), loc(2.6, sgn * 2.75)], 80)
    dw.line(T(wh), fill=255, width=ww(3.0), joint='curve')
dc.polygon(T(outline), fill=HEADC); dw.line(T(outline + [outline[0]]), fill=255, width=ww(2.8), joint='curve')
brow = smooth([loc(0.1, 0), loc(1.0, 0.35), loc(2.2, 0.22), loc(3.3, 0.3), loc(3.9, 0), loc(3.3, -0.3), loc(2.2, -0.22), loc(1.0, -0.35)], 80)
dc.polygon(T(brow), fill=(250, 214, 92)); dw.line(T(brow + [brow[0]]), fill=255, width=ww(2.0), joint='curve')
for sgn in (1, -1):
    ex, ey = loc(1.25, sgn * 0.88); r = 0.30 * a
    dc.ellipse([(ex - r) * k, (ey - r) * k, (ex + r) * k, (ey + r) * k], fill=(250, 250, 240)); dw.ellipse([(ex - r) * k, (ey - r) * k, (ex + r) * k, (ey + r) * k], outline=255, width=ww(2.2))
    r2 = 0.13 * a; ex2, ey2 = loc(1.33, sgn * 0.88)
    dc.ellipse([(ex2 - r2) * k, (ey2 - r2) * k, (ex2 + r2) * k, (ey2 + r2) * k], fill=(10, 10, 20))
    nx, ny = loc(3.5, sgn * 0.5); r3 = 0.09 * a
    dw.ellipse([(nx - r3) * k, (ny - r3) * k, (nx + r3) * k, (ny + r3) * k], fill=255)

# ---------------- the pearl: 0.  The nose is |x_1505| = 0.00068 from it ----------------
nose = np.array(loc(3.98, 0)); pr = 96.0
pc = nose + ht * (pr + HS * abs(orb[-1]) + 4)
for j in range(7):   # flames
    a0 = np.arctan2(ht[1], ht[0]) + (j - 3) * 0.62
    d = np.array([cos(a0), sin(a0)]); e = np.array([-d[1], d[0]])
    fl = smooth([pc + d * pr * 0.9 + e * 22, pc + d * pr * 1.5 + e * 30, pc + d * pr * (2.1 + 0.25 * (j % 2)) - e * 6, pc + d * pr * 1.45 - e * 8, pc + d * pr * 0.9 - e * 22], 40)
    dc.polygon(T(fl), fill=(236, 64, 44) if j % 2 == 0 else (246, 160, 52)); dw.line(T(fl + [fl[0]]), fill=255, width=ww(2.0), joint='curve')
dc.ellipse([(pc[0] - pr) * k, (pc[1] - pr) * k, (pc[0] + pr) * k, (pc[1] + pr) * k], fill=(250, 248, 240))
dw.ellipse([(pc[0] - pr) * k, (pc[1] - pr) * k, (pc[0] + pr) * k, (pc[1] + pr) * k], outline=255, width=ww(3.2))
sp = [(pc[0] + pr * 0.72 * (1 - t) * cos(5.5 * pi * t), pc[1] + pr * 0.72 * (1 - t) * sin(5.5 * pi * t)) for t in np.linspace(0, 0.92, 90)]
dw.line(T(sp), fill=255, width=ww(2.0), joint='curve')

# ---------------- border band ----------------
B0, B1 = 62, 128
dc.rectangle([0, 0, col.size[0], col.size[1]], outline=None)
bandm = Image.new('L', col.size, 0); db = ImageDraw.Draw(bandm)
db.rectangle([0, 0, col.size[0] - 1, col.size[1] - 1], fill=255); db.rounded_rectangle([B1 * k, B1 * k, (W - B1) * k, (H - B1) * k], radius=60 * k, fill=0)
col.paste((24, 40, 112), mask=bandm)
dw.rounded_rectangle([B1 * k, B1 * k, (W - B1) * k, (H - B1) * k], radius=60 * k, outline=255, width=ww(4))
per = [(x, (B0 + B1) / 2) for x in np.arange(B1 + 20, W - B1, 44)] + [(x, H - (B0 + B1) / 2) for x in np.arange(B1 + 20, W - B1, 44)] + \
      [((B0 + B1) / 2, y) for y in np.arange(B1 + 20, H - B1, 44)] + [(W - (B0 + B1) / 2, y) for y in np.arange(B1 + 20, H - B1, 44)]
for x, y in per:
    dw.ellipse([(x - 7) * k, (y - 7) * k, (x + 7) * k, (y + 7) * k], fill=255)

# ---------------- fire ----------------
Wf, Hf = int(W * S), int(H * S)
yy, xx = np.mgrid[0:Hf, 0:Wf].astype(np.float32); xx /= S; yy /= S
gl = 0.5 * np.exp(-((xx * 0.62 + yy * 0.78 - 1650) ** 2) / (2 * 170 ** 2)) * np.exp(-((xx * -0.78 + yy * 0.62 + 300) ** 2) / (2 * 1500 ** 2))
gl += 0.22 * np.exp(-((xx * 0.62 + yy * 0.78 - 2150) ** 2) / (2 * 60 ** 2)) * np.exp(-((xx * -0.78 + yy * 0.62 + 300) ** 2) / (2 * 1500 ** 2))
en = cl.fire(col, wire, ss=ss, seed=23, gloss=gl, pool=0.20, mottle=0.4)
# tray: rounded rectangle, gilt rim, on cloth
def rrect(x0, y0, x1, y1, rad):
    dx = np.maximum(np.maximum(x0 + rad - xx, xx - (x1 - rad)), 0); dy = np.maximum(np.maximum(y0 + rad - yy, yy - (y1 - rad)), 0)
    inside = np.minimum(np.minimum(xx - x0, x1 - xx), np.minimum(yy - y0, y1 - yy))
    return np.where((dx > 0) & (dy > 0), rad - np.hypot(dx, dy), inside)      # signed distance inside (+)
d_out = rrect(22, 22, W - 22, H - 22, 150); d_in = rrect(B0, B0, W - B0, H - B0, 112)
rimw = (B0 - 22) / 2
bump = np.sqrt(np.clip(1 - ((d_out - rimw) / rimw) ** 2, 0, 1)) * rimw * S
gcol, _ = cl.gilt(Hf, Wf, None, bump)
rim_m = (np.clip(d_out * S / 1.5, 0, 1) * np.clip(-d_in * S / 1.5 + 1, 0, 1))[..., None]
en = en * (1 - rim_m) + gcol * rim_m
bg = cl.cloth(Hf, Wf, base=(0.20, 0.075, 0.085))
obj = (d_out > 0).astype(np.float32)
sh = ndi.gaussian_filter(np.roll(np.roll(obj, int(40 * S), 0), int(26 * S), 1), 26 * S)
m = np.clip(d_out * S / 1.5, 0, 1)[..., None]
out = en * m + bg * (1 - 0.7 * sh)[..., None] * (1 - m)
cl.save(out, sys.argv[2] if len(sys.argv) > 2 else 'dragon.png')
