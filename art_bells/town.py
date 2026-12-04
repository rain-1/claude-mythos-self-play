"""town.py — hero fresco: 'The Town Where No Two Bells on One Street Vouch for Each Other'.

Streets = blocks of consecutive primes (2,3), (5,7,11), (13,17,19,23), ...  (street b has b+1 houses).
House = a prime p; its bell tolls every ord_p(2) beats; tower height grows with (p-1)/ord_p(2).
White bunting  p -> q on a street : q's bell also tolls at p's hour (an off-diagonal 1 of the block matrix).
Red cord       p <-> q            : each tolls at the other's hour, i.e. pq is a base-2 pseudoprime.
The determinant is 1 on every street because no red cord runs along a street.

usage: python3 town.py W out.png [rows]
"""
import sys, math
import numpy as np
from PIL import Image
from fresco import Wall, mix, cosmati_band, CONTOUR, SERIF, SERIF_B, SERIF_I

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
out = sys.argv[2] if len(sys.argv) > 2 else "town_proof.png"
R = int(sys.argv[3]) if len(sys.argv) > 3 else 18
rng = np.random.default_rng(11)

# ---------------------------------------------------------------- arithmetic
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]

def order2(p):
    e = 1; x = 2 % p
    while x != 1:
        x = x * 2 % p; e += 1
    return e

NP = R * (R + 3) // 2
PR = primes_upto(20000)[:NP]
ORD = {p: order2(p) for p in PR if p > 2}
street = {}
rows = []
for b in range(1, R + 1):
    ps = PR[(b - 1) * (b + 2) // 2: b * (b + 3) // 2]
    rows.append(ps)
    for p in ps: street[p] = b
strays = [(p, q) for ps in rows for p in ps for q in ps if p != q and q > 2 and (p - 1) % ORD[q] == 0]
cords = [(q, p) for i, q in enumerate(PR) for p in PR[i + 1:] if q > 2 and (p - 1) % ORD[q] == 0 and (q - 1) % ORD[p] == 0]
assert not any(street[a] == street[b] for a, b in cords)
print("houses", NP, "largest prime", PR[-1], "bunting", len(strays), "red cords", len(cords))

# ---------------------------------------------------------------- palette (earths, lime white, azurite, one cinnabar)
SKY_T = (96, 132, 176); SKY_B = (214, 208, 190)
WALLS = [(226, 184, 160), (232, 204, 158), (236, 224, 196), (214, 170, 150), (198, 196, 202), (222, 200, 176),
         (206, 214, 196), (238, 214, 180), (216, 188, 196), (228, 192, 140)]
ROOFS = [(186, 98, 70), (198, 112, 76), (172, 90, 72), (204, 124, 88)]
STONE = [(224, 212, 190), (214, 196, 180), (226, 204, 186), (206, 200, 190)]
EARTH = (200, 186, 136); GREEN = (150, 166, 122); GREEN_D = (104, 128, 96); DARKWIN = (70, 56, 60)
RED = (196, 52, 40); GOLD = (222, 176, 78); LIME = (244, 238, 222)

import json, os
STREETS = "20,161"
if os.path.exists("math/data/final.json"):
    STREETS = format(json.load(open("math/data/final.json"))["checked_blocks"], ",")
wall = Wall(W, ss=2, seed=5)
X0, Y0, X1, Y1 = 150, 150, 3946, 3946          # inside of the frame band
CAP = 3600                                      # caption plaque starts here

# ---------------------------------------------------------------- sky
S = wall.S; k = wall.k
sky = np.zeros((S, S, 3), np.float32)
t = np.clip((np.arange(S) / k - Y0) / (2600.0), 0, 1)[:, None, None] ** 0.8
sky[:] = np.array(SKY_T, np.float32) * (1 - t) + np.array(SKY_B, np.float32) * t
wall.img.paste(Image.fromarray(sky.astype(np.uint8)), (0, 0))
del sky
# gilded sun with rays
sx, sy = 640, 640
for i in range(24):
    a = i * 2 * math.pi / 24
    r1, r2 = 135, (250 if i % 2 == 0 else 200)
    wall.poly([(sx + r1 * math.cos(a - .07), sy + r1 * math.sin(a - .07)), (sx + r2 * math.cos(a), sy + r2 * math.sin(a)),
               (sx + r1 * math.cos(a + .07), sy + r1 * math.sin(a + .07))], GOLD, edge=(150, 104, 50), ew=1.6, ink=False)
wall.disc(sx, sy, 128, (232, 190, 92), edge=(150, 104, 50), ew=3)
wall.disc(sx, sy, 96, (240, 206, 120), edge=None)

# swallows
for (bx, by, bs) in [(1150, 620, 1.0), (1290, 560, 0.8), (1400, 700, 0.9), (2950, 1500, 1.0), (3080, 1440, 0.8), (880, 1180, 0.9), (2760, 520, 0.8)]:
    wall.line([(bx - 34 * bs, by - 10 * bs), (bx - 12 * bs, by - 20 * bs), (bx, by), (bx + 14 * bs, by - 22 * bs), (bx + 38 * bs, by - 14 * bs)], (70, 60, 70), 4.2 * bs)
# ---------------------------------------------------------------- far hills
def hill(cx, base, w, h, col, stripes=None, trees=0, seed=0):
    r = np.random.default_rng(seed)
    xs = np.linspace(cx - w, cx + w, 60)
    ys = base - h * np.cos((xs - cx) / w * math.pi / 2) ** 1.5
    wall.poly([(xs[0], base + 40)] + list(zip(xs, ys)) + [(xs[-1], base + 40)], col, ew=2.4)
    if stripes:
        for j in range(stripes):
            u0 = r.uniform(-0.75, 0.75); wd = r.uniform(0.07, 0.16)
            x0 = cx + u0 * w
            n = 7
            c2 = mix(col, r.choice([(236, 214, 150), (128, 150, 104), (214, 170, 120)]), 0.55)
            y_top = base - h * math.cos(u0 * math.pi / 2) ** 1.5 + 30
            for i in range(n):
                xa = x0 + (i / n - .5) * wd * w
                wall.line([(xa, y_top + 14 + 6 * (i % 2)), (xa + 26, base + 30)], c2, 5)
    for j in range(trees):
        u0 = r.uniform(-0.85, 0.85)
        x = cx + u0 * w; y = base - h * math.cos(u0 * math.pi / 2) ** 1.5 * r.uniform(0.3, 1.0)
        cypress(x, y, r.uniform(34, 60))

def cypress(x, y, h, col=GREEN_D):
    wall.line([(x, y), (x, y - h * 0.2)], (90, 66, 50), 4)
    pts = [(x + 0.16 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(0, math.pi, 12)]
    pts += [(x - 0.16 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(math.pi, 0, 12)]
    wall.poly(pts, col, ew=1.8, ink=False)

HOR = 3040
def cloud(cx, cy, w, seed):
    r = np.random.default_rng(seed)
    n = 7
    for layer, col in ((0, (236, 232, 222)), (1, (250, 247, 238))):
        for i in range(n):
            t = (i + .5) / n
            x = cx + (t - .5) * w
            rr = w * 0.11 * (0.6 + math.sin(t * math.pi)) * r.uniform(0.85, 1.1)
            wall.disc(x, cy - rr * 0.5 - layer * 5, rr - layer * 5, col, edge=(150, 150, 160) if layer == 0 else None, ew=2)
cloud(3250, 760, 620, 1); cloud(3560, 1250, 430, 2); cloud(560, 1500, 520, 3); cloud(960, 2050, 360, 4); cloud(3330, 2020, 300, 5)
hill(520, HOR + 260, 900, 760, (178, 192, 158), stripes=7, trees=9, seed=1)
hill(3620, HOR + 260, 880, 880, (200, 188, 150), stripes=7, trees=8, seed=2)
hill(1100, HOR + 330, 760, 420, (176, 188, 150), stripes=4, trees=5, seed=3)
hill(3050, HOR + 330, 800, 470, (182, 186, 146), stripes=4, trees=6, seed=4)
# little far castles
for (cx, cy, s) in [(520, HOR - 500, 1.0), (3620, HOR - 620, 1.1)]:
    wall.poly([(cx - 46 * s, cy), (cx - 46 * s, cy - 50 * s), (cx + 46 * s, cy - 50 * s), (cx + 46 * s, cy)], (226, 206, 190), ew=2)
    wall.poly([(cx - 12 * s, cy - 50 * s), (cx - 12 * s, cy - 120 * s), (cx + 14 * s, cy - 120 * s), (cx + 14 * s, cy - 50 * s)], (232, 214, 196), ew=2)
    wall.poly([(cx - 46 * s, cy - 50 * s), (cx - 60 * s, cy - 50 * s), (cx - 53 * s, cy - 84 * s)], (190, 104, 76), ew=2, ink=False)

# ---------------------------------------------------------------- the hill the town stands on
CX = 2048
YB = 3250; YT = 870
sc = [0.70 + 0.30 * (b / R) ** 0.9 for b in range(1, R + 1)]
dy = (YB - YT) / sum(sc[1:])
ys = [YT]
for b in range(1, R): ys.append(ys[-1] + dy * sc[b])
PITCH = 3420 / (R + 1.6)
left = [(CX - (b + 1.9) / 2 * PITCH * sc[b - 1] - 40 - 150 * (b / R) ** 3 + 46 * math.sin(b * 0.9 + 1.0) * (b / R), ys[b - 1] + 20) for b in range(1, R + 1)]
right = [(CX + (b + 1.9) / 2 * PITCH * sc[b - 1] + 70 + 150 * (b / R) ** 3 + 46 * math.sin(b * 0.9 + 1.0) * (b / R), ys[b - 1] + 20) for b in range(1, R + 1)]
wall.poly([(CX - 70, YT - 60)] + right + [(right[-1][0] + 60, YB + 330), (left[-1][0] - 60, YB + 330)] + left[::-1], EARTH, ew=3)

# foreground land
wall.poly([(X0, HOR + 250), (X1, HOR + 250), (X1, CAP), (X0, CAP)], (184, 190, 142), ew=0)
anchor = {}

def house(p, x, y, s, b):
    """x = left of front face, y = ground line, s = scale"""
    r = np.random.default_rng(p)
    w = PITCH * s * r.uniform(0.74, 0.86)
    idx = (p - 1) // ORD[p] if p > 2 else 1
    h = PITCH * s * r.uniform(0.60, 0.86) * (1 + 0.13 * min(idx - 1, 3))
    col = WALLS[r.integers(len(WALLS))]
    roof = ROOFS[r.integers(len(ROOFS))]
    sdx, sdy = 0.30 * w, -0.16 * w                     # side face recedes up-right
    side = mix(col, (120, 96, 110), 0.34)
    lit = mix(col, (255, 250, 236), 0.25)
    tower = idx >= 5
    if tower:
        w *= 0.56
        h = PITCH * s * (0.55 + 0.50 * math.log2(idx))
        col = STONE[r.integers(len(STONE))]; side = mix(col, (120, 100, 112), 0.36); lit = mix(col, (255, 252, 240), 0.3)
        x += PITCH * s * 0.08
    # side face, front face
    wall.poly([(x + w, y), (x + w + sdx, y + sdy), (x + w + sdx, y - h + sdy), (x + w, y - h)], side)
    wall.poly([(x, y), (x + w, y), (x + w, y - h), (x, y - h)], col)
    hc = mix(side, (90, 70, 84), 0.30)
    for yy in np.arange(y - h + 9, y - 3, 10.0):          # verdaccio hatching along the receding courses
        wall.line([(x + w + 3, yy), (x + w + sdx - 3, yy + sdy)], hc, 1.5)
    for i in range(3):                                      # a soft core shadow at the turning edge
        wall.line([(x + w - 5 - 6 * i, y - h + 4), (x + w - 5 - 6 * i, y - 4)], mix(col, (120, 96, 110), 0.20 - 0.05 * i), 2.2)
    wall.poly([(x + 3, y - 3), (x + w * 0.16, y - 3), (x + w * 0.16, y - h + 3), (x + 3, y - h + 3)], lit, edge=None)
    top = y - h
    if not tower:      # shadow under the eaves, and a darker foot
        wall.poly([(x + 2, top + 2), (x + w - 2, top + 2), (x + w - 2, top + h * 0.085), (x + 2, top + h * 0.085)], mix(col, (120, 96, 110), 0.22), edge=None)
        wall.poly([(x + 2, y - 2), (x + w - 2, y - 2), (x + w - 2, y - h * 0.06), (x + 2, y - h * 0.06)], mix(col, (150, 120, 100), 0.18), edge=None)
    if tower:
        # belfry: open arch with a bell, corbelled crown, pyramid cap
        bw = w * 0.42; bh = w * 0.62
        wall.arch(x + w / 2, top + bh + w * 0.22, bw, bh, DARKWIN)
        wall.disc(x + w / 2, top + w * 0.22 + bh * 0.52, bw * 0.24, GOLD, edge=(120, 84, 40), ew=1.4)
        wall.poly([(x + w + sdx * .3, top + bh * 1.2 + sdy * .3), (x + w + sdx * .7, top + bh * 1.2 + sdy * .7),
                   (x + w + sdx * .7, top + w * .3 + sdy * .7), (x + w + sdx * .3, top + w * .3 + sdy * .3)], DARKWIN, ew=1.5, ink=False)
        cw = w * 0.07
        wall.poly([(x - cw, top), (x + w + cw, top), (x + w + cw, top - w * 0.16), (x - cw, top - w * 0.16)], lit)
        wall.poly([(x + w + cw, top), (x + w + sdx + cw, top + sdy), (x + w + sdx + cw, top + sdy - w * 0.16), (x + w + cw, top - w * 0.16)], side)
        if r.random() < 0.55:
            n = 3
            for i in range(n):          # merlons
                mx = x - cw + (w + 2 * cw) * (i / n + 0.08)
                wall.poly([(mx, top - w * 0.16), (mx + (w + 2 * cw) / n * 0.6, top - w * 0.16), (mx + (w + 2 * cw) / n * 0.6, top - w * 0.36), (mx, top - w * 0.36)], lit)
            apex = (x + w / 2, top - w * 0.36)
        else:
            ax, ay = x + w / 2 + sdx / 2, top - w * 0.16 - w * 0.75 + sdy / 2
            wall.poly([(x - cw, top - w * 0.16), (x + w + cw, top - w * 0.16), (ax, ay)], roof)
            wall.poly([(x + w + cw, top - w * 0.16), (x + w + sdx + cw, top + sdy - w * 0.16), (ax, ay)], mix(roof, (90, 50, 50), 0.3))
            apex = (ax, ay)
        # slit windows
        for j in range(int(h / (w * 1.25)) - 1):
            wy = top + bh + w * 0.75 + j * w * 1.2
            if wy < y - w * 0.5:
                wall.arch(x + w / 2, wy + w * 0.34, w * 0.15, w * 0.34, DARKWIN, ew=1.2)
    else:
        kind = r.integers(3)
        if kind == 0:      # gable to the front
            ax, ay = x + w / 2, top - w * 0.42
            wall.poly([(x - 4, top), (x + w + 4, top), (ax, ay)], col)
            wall.poly([(x + w + 4, top), (x + w + sdx, top + sdy), (ax + sdx, ay + sdy), (ax, ay)], roof)
            wall.line([(x - 8, top + 2), (ax, ay - 3), (x + w + 8, top + 2)], roof, 9)
            wall.disc(ax, ay + w * 0.24, w * 0.07, DARKWIN, ew=1.2)
            apex = (ax, ay)
        elif kind == 1:    # hipped tile roof
            rh = w * 0.34
            wall.poly([(x - 6, top), (x + w + 6, top), (x + w - w * 0.1 + sdx * .5, top - rh + sdy * .5), (x + w * 0.2 + sdx * .5, top - rh + sdy * .5)], roof)
            wall.poly([(x + w + 6, top), (x + w + sdx + 6, top + sdy), (x + w - w * 0.1 + sdx * .5, top - rh + sdy * .5)], mix(roof, (90, 50, 50), 0.3))
            for i in range(1, 6):
                xa = x + w * i / 6
                wall.line([(xa, top - 2), (x + w * 0.2 + sdx * .5 + (w * 0.7) * i / 6, top - rh + sdy * .5 + 2)], mix(roof, (110, 50, 40), 0.5), 1.6)
            apex = (x + w * 0.55 + sdx * .5, top - rh + sdy * .5)
        else:              # flat roof with an altana / parapet
            wall.poly([(x, top), (x + w, top), (x + w + sdx, top + sdy), (x + sdx, top + sdy)], mix(col, (150, 120, 110), 0.3))
            wall.poly([(x - 3, top), (x + w + 3, top), (x + w + 3, top - w * 0.1), (x - 3, top - w * 0.1)], lit)
            apex = (x + w / 2, top - w * 0.1)
        # windows and a door
        nw = 2 if w > PITCH * s * 0.78 else 1
        floors = max(1, int(h / (PITCH * s * 0.42)))
        for fl in range(floors):
            wy = top + h * (fl + 0.62) / (floors + 0.4)
            for i in range(nw + (1 if idx == 2 else 0)):
                wx = x + w * (i + 1) / (nw + 1 + (1 if idx == 2 else 0))
                if fl == floors - 1 and i == 0:
                    wall.arch(wx, y, w * 0.2, w * 0.36, DARKWIN, ew=1.4)
                else:
                    wall.arch(wx, wy, w * 0.13, w * 0.24, DARKWIN, ew=1.2)
        wall.arch(x + w + sdx * 0.5, top + h * 0.45 + sdy * .5, w * 0.08, w * 0.2, DARKWIN, ew=1.0)
    anchor[p] = apex

def duomo(x, y, s):
    """the summit: 2 has no bell (a dome), 3 has the campanile"""
    u = PITCH * s
    # nave
    wall.poly([(x + u * .9, y), (x + u * 1.5, y - u * .28), (x + u * 1.5, y - u * 1.3), (x + u * .9, y - u * 1.02)], (198, 180, 172))
    wall.poly([(x, y), (x + u * .9, y), (x + u * .9, y - u * 1.02), (x, y - u * 1.02)], (238, 226, 204))
    for i in range(5):       # marble stripes
        yy = y - u * (0.12 + 0.19 * i)
        wall.line([(x + 2, yy), (x + u * .9 - 2, yy)], (150, 160, 150), 5)
    wall.poly([(x - 5, y - u * 1.02), (x + u * .9 + 5, y - u * 1.02), (x + u * .45, y - u * 1.5)], (238, 226, 204))
    wall.disc(x + u * .45, y - u * 1.12, u * .12, DARKWIN, ew=1.5)
    wall.arch(x + u * .45, y, u * .26, u * .46, DARKWIN)
    # dome (2): no bell
    cx, cy = x + u * 1.05, y - u * 1.42
    pts = [(cx + u * .42 * math.cos(t), cy - u * .52 * math.sin(t)) for t in np.linspace(0, math.pi, 24)]
    wall.poly([(cx - u * .42, cy + u * .12), (cx + u * .42, cy + u * .12)][::-1] + pts[::-1][::-1], (200, 112, 82))
    wall.poly([(cx - u * .44, cy + u * .12), (cx + u * .44, cy + u * .12), (cx + u * .44, cy), (cx - u * .44, cy)], (236, 222, 200))
    for t in (0.6, 1.1, math.pi / 2, 2.04, 2.54):
        wall.line([(cx + u * .42 * math.cos(t), cy - u * .52 * math.sin(t)), (cx + u * .05 * math.cos(t), cy - u * .52)], (236, 222, 200), 3)
    wall.disc(cx, cy - u * .58, u * .06, GOLD, ew=1.5)
    anchor[2] = (cx, cy - u * .64)
    # campanile (3)
    tx = x - u * .62; tw = u * .44; th = u * 2.3
    wall.poly([(tx + tw, y), (tx + tw + u * .14, y - u * .08), (tx + tw + u * .14, y - th - u * .08), (tx + tw, y - th)], (190, 170, 166))
    wall.poly([(tx, y), (tx + tw, y), (tx + tw, y - th), (tx, y - th)], (236, 220, 200))
    for i in range(1, 5):
        wall.line([(tx, y - th * i / 5), (tx + tw, y - th * i / 5)], (160, 130, 120), 2.5)
    wall.arch(tx + tw / 2, y - th + u * .52, tw * .46, u * .4, DARKWIN)
    wall.disc(tx + tw / 2, y - th + u * .3, tw * .12, GOLD, edge=(120, 84, 40), ew=1.4)
    wall.poly([(tx - 6, y - th), (tx + tw + 6, y - th), (tx + tw / 2 + u * .07, y - th - u * .6)], (198, 112, 76))
    anchor[3] = (tx + tw / 2 + u * .07, y - th - u * .6)

# ---------------------------------------------------------------- streets, top first
pos = {}
for b in range(1, R + 1):
    s = sc[b - 1]; y = ys[b - 1]
    ps = rows[b - 1]
    n = len(ps)
    x_left = CX - n / 2 * PITCH * s + 46 * math.sin(b * 0.9 + 1.0) * (b / R)
    # terrace wall under the street
    wall.poly([(x_left - 30, y + 6), (x_left + n * PITCH * s + 50, y + 6), (x_left + n * PITCH * s + 60, y + 34 * s), (x_left - 40, y + 34 * s)],
              mix(EARTH, (150, 120, 96), 0.35), ew=2)
    if b == 1:
        duomo(CX - PITCH * s * 0.45, y, s * 1.25)
        continue
    order = list(range(n))[::-1]            # right to left so side faces tuck behind neighbours
    for i in order:
        p = ps[i]
        jit = np.random.default_rng(p + 7).uniform(-0.05, 0.05) * PITCH * s
        house(p, x_left + i * PITCH * s + jit, y + np.random.default_rng(p + 9).uniform(-6, 6), s, b)
    # a few cypresses and trees at street ends
    if b % 3 == 0:
        cypress(x_left - 40, y + 10, 90 * s)
    if b % 4 == 1:
        cypress(x_left + n * PITCH * s + 75, y + 10, 100 * s)

# foreground fields
fr = np.random.default_rng(21)
for (fx, fy, fw, fh, c) in [(230, 3478, 640, 100, (212, 196, 130)), (960, 3490, 620, 90, (156, 176, 120)), (2600, 3490, 560, 90, (206, 186, 126)),
                            (3230, 3478, 600, 100, (150, 172, 118))]:
    sk = 50
    wall.poly([(fx, fy + fh), (fx + fw, fy + fh), (fx + fw + sk, fy), (fx + sk, fy)], c, ew=2)
    for i in range(1, 14):
        xa = fx + fw * i / 14
        wall.line([(xa, fy + fh - 3), (xa + sk, fy + 3)], mix(c, (110, 120, 80), 0.45), 2.2)
for i in range(18):
    x = fr.choice([fr.uniform(200, 1800), fr.uniform(2450, 3880)]); y = fr.uniform(3500, 3590)
    cypress(x, y, fr.uniform(60, 100))

# ---------------------------------------------------------------- town wall with a gate
yw = YB + 56
xl = left[-1][0] - 90; xr = right[-1][0] + 90
n = 46
for i in range(n):
    xa = xl + (xr - xl) * i / n; xb = xl + (xr - xl) * (i + 1) / n
    sag = lambda x: 26 * math.sin((x - xl) / (xr - xl) * math.pi)
    col = (226, 196, 170) if i % 2 == 0 else (220, 188, 162)
    wall.poly([(xa, yw + 150 + sag(xa)), (xb, yw + 150 + sag(xb)), (xb, yw + sag(xb)), (xa, yw + sag(xa))], (226, 186, 160), edge=None)
    mw = (xb - xa) * 0.56
    wall.poly([(xa, yw + sag(xa)), (xa + mw, yw + sag(xa)), (xa + mw, yw - 30 + sag(xa)), (xa, yw - 30 + sag(xa))], (232, 204, 178), ew=2)
wall.line([(xl + (xr - xl) * i / 60, yw + 26 * math.sin(i / 60 * math.pi)) for i in range(61)], CONTOUR, 2.6, ink=True)
wall.line([(xl + (xr - xl) * i / 60, yw + 150 + 26 * math.sin(i / 60 * math.pi)) for i in range(61)], CONTOUR, 2.6, ink=True)
for i in range(1, 9):       # masonry courses
    for j in range(0, 60, 2):
        xa = xl + (xr - xl) * (j + (i % 2)) / 60
        wall.line([(xa, yw + 150 * i / 9 + 26 * math.sin((xa - xl) / (xr - xl) * math.pi) - 8), (xa, yw + 150 * i / 9 + 26 * math.sin((xa - xl) / (xr - xl) * math.pi) + 8)], (176, 140, 120), 1.6)
# wall towers
for tx in [xl - 10, xl + (xr - xl) * 0.27, xl + (xr - xl) * 0.73, xr - 70]:
    ty = yw + 26 * math.sin((tx - xl) / (xr - xl) * math.pi)
    wall.poly([(tx + 80, ty + 160), (tx + 104, ty + 148), (tx + 104, ty - 82), (tx + 80, ty - 70)], (188, 160, 146))
    wall.poly([(tx, ty + 160), (tx + 80, ty + 160), (tx + 80, ty - 70), (tx, ty - 70)], (234, 208, 182))
    for i in range(3):
        wall.poly([(tx + i * 30 - 2, ty - 70), (tx + i * 30 + 18, ty - 70), (tx + i * 30 + 18, ty - 98), (tx + i * 30 - 2, ty - 98)], (238, 214, 190), ew=2)
    wall.arch(tx + 40, ty + 30, 16, 44, DARKWIN, ew=1.4)
# gate
gx = CX; gy = yw + 26
wall.poly([(gx - 120, gy + 152), (gx + 120, gy + 152), (gx + 120, gy - 150), (gx - 120, gy - 150)], (238, 214, 188))
wall.poly([(gx + 120, gy + 152), (gx + 150, gy + 138), (gx + 150, gy - 164), (gx + 120, gy - 150)], (190, 162, 148))
for i in range(5):
    wall.poly([(gx - 124 + i * 52, gy - 150), (gx - 124 + i * 52 + 34, gy - 150), (gx - 124 + i * 52 + 34, gy - 186), (gx - 124 + i * 52, gy - 186)], (242, 220, 196), ew=2)
wall.arch(gx, gy + 152, 120, 200, DARKWIN, ew=3)
wall.arch(gx, gy - 60, 34, 54, (226, 176, 150), ew=2)
# road from the gate
road = [(gx - 60, gy + 152), (gx + 60, gy + 152), (gx + 150, CAP - 60), (gx + 300, CAP), (gx + 40, CAP), (gx - 30, CAP - 70)]
wall.poly(road, (230, 212, 176), ew=2.2)
# a few townspeople on the road and under the wall (decoration, none of them red)
def person(x, y, h, robe, hood=None):
    wall.poly([(x - 0.24 * h, y), (x + 0.24 * h, y), (x + 0.13 * h, y - 0.70 * h), (x - 0.13 * h, y - 0.70 * h)], robe, ew=1.8, ink=False)
    wall.disc(x, y - 0.80 * h, 0.125 * h, hood if hood else (228, 194, 164), edge=CONTOUR, ew=1.5)
    wall.line([(x - 0.13 * h, y - 0.52 * h), (x + 0.2 * h, y - 0.36 * h)], mix(robe, (60, 50, 60), 0.35), 2.0)
pr = np.random.default_rng(77)
ROBES = [(96, 124, 160), (206, 172, 96), (128, 150, 110), (150, 110, 90), (236, 228, 208), (170, 150, 176)]
for (px_, py_) in [(gx + 20, gy + 200), (gx + 95, gy + 262), (gx + 60, gy + 250), (gx + 190, CAP - 22), (gx - 330, gy + 196), (gx - 395, gy + 200),
                   (gx + 520, gy + 198), (gx - 900, gy + 206), (gx + 1010, gy + 204), (gx + 1070, gy + 206), (gx - 1500, gy + 204)]:
    person(px_, py_, pr.uniform(54, 66), ROBES[pr.integers(len(ROBES))], hood=None if pr.random() < 0.6 else (236, 228, 208))
# ---------------------------------------------------------------- bunting (strays) and red cords (pseudoprimes)
def sagline(a, b, sag, n=40):
    (x0, y0), (x1, y1) = a, b
    return [(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t + sag * 4 * t * (1 - t)) for t in np.linspace(0, 1, n)]

for (p, q) in strays:
    a, b_ = anchor[p], anchor[q]
    L = math.hypot(a[0] - b_[0], a[1] - b_[1])
    pts = sagline(a, b_, 0.16 * L + 14, 60)
    wall.line(pts, (96, 80, 70), 2.0)
    m = max(4, int(L / 30))
    for i in range(m):
        t = (i + 0.5) / m
        j = int(t * 59)
        x, y = pts[j]
        c = [LIME, (240, 214, 150), LIME, (190, 206, 214)][i % 4]
        wall.poly([(x - 10, y), (x + 10, y), (x, y + 24)], c, ew=1.4, ink=False)

near = [c for c in cords if abs(street[c[0]] - street[c[1]]) <= 2]
print("cords within two streets:", len(near), [(q, p, q * p) for q, p in near])
for (q, p) in sorted(cords, key=lambda c: -abs(street[c[0]] - street[c[1]])):
    a, b_ = anchor[q], anchor[p]
    L = math.hypot(a[0] - b_[0], a[1] - b_[1])
    pts = sagline(a, b_, 0.035 * L, 80)
    if (q, p) in near:
        wall.line(pts, (120, 30, 28), 7.5)
        wall.line(pts, RED, 5.0)
        for e in (a, b_):
            wall.line([(e[0], e[1]), (e[0], e[1] - 44)], (90, 60, 50), 3)
            wall.poly([(e[0], e[1] - 44), (e[0] + 40, e[1] - 33), (e[0], e[1] - 20)], RED, ew=1.6, ink=False)
    else:
        wall.line(pts, (212, 138, 120), 1.9)

# ---------------------------------------------------------------- caption plaque and frame
wall.poly([(X0, CAP), (X1, CAP), (X1, Y1), (X0, Y1)], (236, 226, 204), ew=3)
wall.line([(X0 + 30, CAP + 22), (X1 - 30, CAP + 22)], (150, 70, 54), 3)
wall.line([(X0 + 30, Y1 - 22), (X1 - 30, Y1 - 22)], (150, 70, 54), 3)
INK = (92, 44, 36)
wall.text(2048, CAP + 84, "THE TOWN WHERE NO TWO BELLS ON ONE STREET VOUCH FOR EACH OTHER", 66, INK, font=SERIF, spacing=0.09)
wall.text(2048, CAP + 172, f"Streets are the blocks of consecutive primes (2,3), (5,7,11), (13,17,19,23), …   {NP} houses up to {PR[-1]}.   "
          "The bell of p tolls every ord(2 mod p) beats;  the more often, the taller its tower.", 43, INK, font=SERIF_I)
wall.text(2048, CAP + 228, f"White bunting from p to q: the bell of q also tolls at p's own hour, p − 1  (the {len(strays)} stray ones of the matrices).   "
          f"Red cord: each tolls at the other's hour, so pq is a pseudoprime  ({len(cords)} cords, {len(near)} bold: two streets apart or less).", 43, INK, font=SERIF_I)
wall.text(2048, CAP + 284, "A street's determinant is 1 unless its bunting closes into a ring, and the shortest ring is a red cord along the street.   None on the first %s streets   (MathOverflow 518397)." % STREETS,
          44, INK, font=SERIF_I)
cosmati_band(wall, 40, 40, 4056, 4056, 110, ((186, 70, 54), (86, 118, 160), GOLD, (84, 52, 44)))

arr = wall.age(losses=3, cracks=6, seed=3,
               loss_seeds=[(0.94, 0.09, 0.042), (0.045, 0.60, 0.03), (0.975, 0.70, 0.03)])
Image.fromarray(arr).save(out)
print("saved", out)
