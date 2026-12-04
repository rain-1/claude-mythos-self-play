"""dovecote.py — fresco: 'Four Doves in Four Hundred Holes' (the long view).

Hole s (s = 0..399, read like a page): throw away the first s primes, then cut streets of 2, 3, 4, ... houses.
The question's partition is s = 0.  A hole is empty once some street holds a pseudoprime pair (a 2-cycle,
determinant 0); the number under it is that street, and the hole is darker the sooner it happens.
A dove sits in every hole that is still clean.

usage: python3 dovecote.py W out.png shifts.json
"""
import sys, math, json
import numpy as np
from PIL import Image
from fresco import Wall, mix, cosmati_band, CONTOUR, SERIF, SERIF_B, SERIF_I

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
out = sys.argv[2] if len(sys.argv) > 2 else "dovecote_proof.png"
D = json.load(open(sys.argv[3] if len(sys.argv) > 3 else "math/data/final32.json"))
offs = D["offsets"][:400]; surv = [s for s in range(400) if offs[s] == 0]; last_block = D["checked_blocks"]
shifts = [dict(c=s, block=offs[s]) for s in range(400)]

RED = (196, 52, 40); GOLD = (224, 180, 84); LIME = (246, 241, 226); INK = (92, 44, 36)
BRICK = (226, 190, 164); BRICK2 = (218, 178, 152)
TONES = [(74, 58, 62), (128, 84, 74), (176, 122, 92), (212, 170, 120), (232, 212, 168)]   # sooner ... later
EDGES = [30, 60, 300, 3000]
AZ = (104, 140, 184)

wall = Wall(W, ss=2, seed=4)
X0, Y0, X1, Y1 = 150, 150, 3946, 3946
CAP = 3560
S = wall.S; k = wall.k
sky = np.zeros((S, S, 3), np.float32)
t = np.clip((np.arange(S) / k - Y0) / 3000.0, 0, 1)[:, None, None] ** 0.9
sky[:] = np.array((122, 152, 188), np.float32) * (1 - t) + np.array((228, 216, 192), np.float32) * t
wall.img.paste(Image.fromarray(sky.astype(np.uint8)), (0, 0)); del sky

# ground and far hills
def hill(cx, base, w, h, col):
    xs = np.linspace(cx - w, cx + w, 60)
    ys = base - h * np.cos((xs - cx) / w * math.pi / 2) ** 1.5
    wall.poly([(xs[0], base + 40)] + list(zip(xs, ys)) + [(xs[-1], base + 40)], col, ew=2.4)
hill(300, 3420, 900, 520, (188, 196, 166)); hill(3800, 3420, 900, 620, (194, 190, 160))
wall.poly([(X0, 3400), (X1, 3400), (X1, CAP), (X0, CAP)], (186, 190, 140), ew=0)

def cypress(x, y, h, col=(104, 128, 96)):
    wall.line([(x, y), (x, y - h * 0.2)], (90, 66, 50), 6)
    pts = [(x + 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(0, math.pi, 14)]
    pts += [(x - 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(math.pi, 0, 14)]
    wall.poly(pts, col, ew=2.4, ink=False)
# a path, a low garden wall, cypresses
wall.poly([(1700, CAP), (2500, CAP), (2250, 3440), (1950, 3440)], (232, 216, 180), ew=2.2)
for (xa, xb) in ((X0, 600), (3650, X1)):
    wall.poly([(xa, 3440), (xb, 3440), (xb, 3380), (xa, 3380)], (226, 200, 176), ew=2.4)
    for x in np.arange(xa + 20, xb - 30, 64):
        wall.poly([(x, 3380), (x + 36, 3380), (x + 36, 3352), (x, 3352)], (232, 208, 184), ew=2)
for (x, h) in ((300, 760), (470, 520), (3760, 640), (3880, 420)):
    cypress(x, 3385, h)
# the tower
TX0, TX1 = 600, 3496
TY0, TY1 = 700, 3460
wall.poly([(TX1, TY1), (TX1 + 150, TY1 - 70), (TX1 + 150, TY0 - 70), (TX1, TY0)], (186, 150, 134))
wall.poly([(TX0, TY1), (TX1, TY1), (TX1, TY0), (TX0, TY0)], BRICK)
# brick courses
r = np.random.default_rng(3)
nc = 92
for i in range(nc):
    y = TY0 + (TY1 - TY0) * i / nc
    wall.line([(TX0, y), (TX1, y)], (200, 156, 132), 1.6)
    off = (i % 2) * 36
    for x in np.arange(TX0 + off, TX1, 72):
        wall.line([(x, y), (x, y + (TY1 - TY0) / nc)], (200, 156, 132), 1.6)
# roof
wall.poly([(TX0 - 120, TY0), (TX1 + 120, TY0), (TX1 + 270, TY0 - 70), (TX1 + 60, TY0 - 330), (TX0 + 240, TY0 - 330)], (192, 104, 74), ew=3)
wall.poly([(TX1 + 120, TY0), (TX1 + 270, TY0 - 70), (TX1 + 60, TY0 - 330)], (160, 84, 66), ew=3)
for i in range(1, 40):
    xa = TX0 - 120 + (TX1 - TX0 + 240) * i / 40; xb = TX0 + 240 + (TX1 - TX0 - 180) * i / 40
    wall.line([(xa, TY0 - 4), (xb, TY0 - 326)], (150, 76, 58), 2)
for j in range(1, 6):
    yy = TY0 - 330 * j / 6
    wall.line([(TX0 - 120 + 360 * j / 6, yy), (TX1 + 120 - 60 * j / 6, yy)], (150, 76, 58), 1.6)
wall.poly([(TX0 - 60, TY0), (TX1 + 60, TY0), (TX1 + 60, TY0 + 46), (TX0 - 60, TY0 + 46)], LIME, ew=2.6)
# lantern with a gold ball
lx = (TX0 + TX1) / 2 + 150
wall.poly([(lx - 70, TY0 - 330), (lx + 70, TY0 - 330), (lx + 70, TY0 - 430), (lx - 70, TY0 - 430)], LIME, ew=2.6)
wall.arch(lx, TY0 - 334, 50, 78, (74, 58, 62), ew=2)
wall.poly([(lx - 96, TY0 - 430), (lx + 96, TY0 - 430), (lx, TY0 - 520)], (192, 104, 74), ew=2.6)
wall.disc(lx, TY0 - 536, 20, GOLD, edge=(150, 104, 50), ew=2)

def dove(cx, cy, s, red=False):
    body = [(cx - 0.9 * s, cy - 0.1 * s), (cx - 0.5 * s, cy - 0.55 * s), (cx + 0.15 * s, cy - 0.62 * s), (cx + 0.55 * s, cy - 0.35 * s),
            (cx + 1.25 * s, cy - 0.30 * s), (cx + 1.05 * s, cy - 0.05 * s), (cx + 0.5 * s, cy + 0.12 * s), (cx - 0.3 * s, cy + 0.3 * s), (cx - 0.8 * s, cy + 0.2 * s)]
    wall.poly(body, LIME, edge=(110, 96, 100), ew=2.0, ink=True)
    wall.disc(cx - 0.72 * s, cy - 0.62 * s, 0.34 * s, LIME, edge=(110, 96, 100), ew=2.0)
    wall.poly([(cx - 1.03 * s, cy - 0.66 * s), (cx - 1.28 * s, cy - 0.56 * s), (cx - 1.0 * s, cy - 0.5 * s)], GOLD, edge=None)
    wall.disc(cx - 0.8 * s, cy - 0.68 * s, 0.06 * s, (60, 50, 50), edge=None)
    wall.line([(cx - 0.3 * s, cy - 0.25 * s), (cx + 0.3 * s, cy - 0.32 * s), (cx + 0.8 * s, cy - 0.2 * s)], (170, 164, 168), 2.4)
    if red:
        wall.poly([(cx - 0.62 * s, cy - 0.34 * s), (cx - 0.48 * s, cy - 0.42 * s), (cx - 0.3 * s, cy + 0.26 * s), (cx - 0.5 * s, cy + 0.28 * s)], RED, edge=None)

NX = NY = 20
gx0, gx1 = TX0 + 110, TX1 - 40
gy0, gy1 = TY0 + 150, TY1 - 150
cw = (gx1 - gx0) / NX; ch = (gy1 - gy0) / NY
for j in range(NX):
    wall.text(gx0 + (j + .5) * cw, gy0 - 44, str(j), 44, INK, font=SERIF)
for i in range(NY):
    wall.text(gx0 - 56, gy0 + (i + .45) * ch, str(i * 20), 44, INK, font=SERIF)
for f in shifts:
    c = f["c"]; i, j = divmod(c, NX)
    cx = gx0 + (j + .5) * cw; yb = gy0 + (i + 0.70) * ch
    hw = cw * 0.60; hh = ch * 0.60
    if f["block"] == 0:
        col = AZ
    else:
        col = TONES[int(np.searchsorted(EDGES, f["block"]))]
    wall.arch(cx, yb, hw, hh, col, edge=(84, 52, 44), ew=2.6)
    wall.poly([(cx - hw * 0.72, yb), (cx + hw * 0.72, yb), (cx + hw * 0.72, yb + ch * 0.07), (cx - hw * 0.72, yb + ch * 0.07)],
              RED if c == 0 else LIME, ew=2.0)
    if f["block"] == 0:
        dove(cx + hw * 0.02, yb - hh * 0.14, hw * 0.37, red=False)
    else:
        wall.text(cx, yb + ch * 0.185, str(f["block"]), 30, (110, 60, 48), font=SERIF)
# legend along the foot of the wall
ly = TY1 - 78
labels = ["street ≤ 30", "≤ 60", "≤ 300", "≤ 3,000", "later"]
lx0 = gx0 + 30
wall.text(lx0 + 160, ly, "first street to fail:", 46, INK, font=SERIF_I)
for i, (tcol, lab) in enumerate(zip(TONES, labels)):
    x = lx0 + 430 + i * 440
    wall.arch(x, ly + 34, 62, 70, tcol, edge=(84, 52, 44), ew=2.2)
    wall.text(x + 50, ly, lab, 44, INK, font=SERIF, anchor="lm")

# caption
wall.poly([(X0, CAP), (X1, CAP), (X1, Y1), (X0, Y1)], (236, 226, 204), ew=3)
wall.line([(X0 + 30, CAP + 22), (X1 - 30, CAP + 22)], (150, 70, 54), 3)
wall.line([(X0 + 30, Y1 - 22), (X1 - 30, Y1 - 22)], (150, 70, 54), 3)
n = len(surv)
ones = ["", "ONE", "TWO", "THREE", "FOUR", "FIVE", "SIX", "SEVEN", "EIGHT", "NINE"]
tens = {2: "TWENTY", 3: "THIRTY", 4: "FORTY", 5: "FIFTY"}
words = ((tens[n // 10] + ("-" + ones[n % 10] if n % 10 else "")) if n // 10 in tens else str(n)) + " DOVES"
wall.text(2048, CAP + 92, words + " IN FOUR HUNDRED HOLES", 84, INK, font=SERIF, spacing=0.10)
wall.text(2048, CAP + 190, "Hole s: throw away the first s primes, then cut streets of 2, 3, 4, … houses.  It goes dark at the first street that holds two vouching bells", 54, INK, font=SERIF_I)
wall.text(2048, CAP + 262, "(a ring of two; the number under it is that street).  After %s streets a dove sits in each hole still clean: %d of 400." % (format(last_block, ","), n), 54, INK, font=SERIF_I)
wall.text(2048, CAP + 334, "The question asked about s = 0, on the red sill: one of the lucky ones.   (MathOverflow 518397)", 54, INK, font=SERIF_I)
cosmati_band(wall, 40, 40, 4056, 4056, 110, ((186, 70, 54), (86, 118, 160), GOLD, (84, 52, 44)))
arr = wall.age(losses=3, cracks=6, seed=21, loss_seeds=[(0.06, 0.10, 0.04), (0.96, 0.30, 0.03), (0.045, 0.72, 0.022)])
Image.fromarray(arr).save(out)
print("saved", out)
