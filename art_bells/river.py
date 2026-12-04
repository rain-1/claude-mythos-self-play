"""river.py — fresco: the long view.  Every pseudoprime pair short enough to lie on one street, and where it lies.

Each terrace is a pair of neighbouring streets (blocks b and b+1), both drawn one street-length long:
from the frame to the river is one whole street; the river is the boundary between the two blocks.
The two towers stand at their true places along the streets (milestones every tenth of a street).
A red cord joins two bells that vouch for each other (pq is a base-2 pseudoprime).
A counterexample to the determinant conjecture is a cord that does not cross the water.

usage: python3 river.py W out.png final.json [near|bases]
"""
import sys, math, json
import numpy as np
from PIL import Image
from fresco import Wall, mix, cosmati_band, CONTOUR, SERIF, SERIF_B, SERIF_I

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
out = sys.argv[2] if len(sys.argv) > 2 else "river_proof.png"
MODE = sys.argv[4] if len(sys.argv) > 4 else "near"
D = json.load(open(sys.argv[3] if len(sys.argv) > 3 else "math/data/final.json"))

def place(r):
    """signed places of the two towers, in street lengths from the river (negative = left bank)"""
    b = r["block"]; E = b * (b + 3) // 2
    g1 = (E - r["kq"] + 0.5) / (b + 1.0)
    if r["apart"] == 0:
        g2 = -(E - r["kp"] + 0.5) / (b + 1.0)
    else:
        g2 = (r["kp"] - E - 0.5) / (b + 2.0) + (r["apart"] - 1)
    return -g1, g2

rows = []
if MODE == "near":
    close = sorted(D["close"], key=lambda r: r["block"])
    same = [r for r in close if r["apart"] == 0]
    for r in close:
        xa, xb = place(r)
        rows.append(dict(left="street %s" % format(r["block"], ","), right="street %s" % format(r["block"] + 1, ","),
                         towers=[(xa, r["q"]), (xb, r["p"])], seed=r["q"]))
else:
    BASES = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
    nfail = 0
    for a in BASES:
        if a == 2:
            rows.append(dict(left="base 2", right="", towers=[], seed=2,
                             note="no two vouching bells share a street, in %s streets" % format(D["checked_blocks"], ",")))
            continue
        import os
        if not os.path.exists("math/data/base%d.json" % a):
            continue
        Bj = json.load(open("math/data/base%d.json" % a))
        ins = sorted([r for r in Bj["close"] if r["apart"] == 0], key=lambda r: r["block"])
        if ins:
            r = ins[0]; nfail += 1
            xa, xb = place(r)
            rows.append(dict(left="base %d  ·  street %s" % (a, format(r["block"], ",")), right="street %s" % format(r["block"] + 1, ","), towers=[(xa, r["q"]), (xb, r["p"])], seed=r["q"],
                             more=len(Bj["bad"]) - 1))
        else:
            rows.append(dict(left="base %d" % a, right="", towers=[], seed=a, note="none in the first %s streets" % format(Bj["blocks"], ",")))
N = len(rows)

RED = (196, 52, 40); GOLD = (224, 180, 84); LIME = (246, 241, 226); INK = (92, 44, 36)
WATER = (104, 140, 184); WATER_L = (150, 178, 206)
LANDS = [(196, 200, 150), (214, 200, 146), (184, 196, 150), (220, 206, 158)]
DARKWIN = (70, 56, 60)

wall = Wall(W, ss=2, seed=8)
X0, Y0, X1, Y1 = 150, 150, 3946, 3946
CAP = 3560
S = wall.S; k = wall.k
HOR = 760
sky = np.zeros((S, S, 3), np.float32)
t = np.clip((np.arange(S) / k - Y0) / 700.0, 0, 1)[:, None, None]
sky[:] = np.array((112, 144, 184), np.float32) * (1 - t) + np.array((226, 216, 194), np.float32) * t
wall.img.paste(Image.fromarray(sky.astype(np.uint8)), (0, 0)); del sky

# far mountains
def mount(cx, base, w, h, col):
    xs = np.linspace(cx - w, cx + w, 50)
    ys = base - h * (1 - np.abs((xs - cx) / w) ** 1.3)
    wall.poly([(xs[0], base + 30)] + list(zip(xs, ys)) + [(xs[-1], base + 30)], col, ew=2.4)
mount(700, HOR, 800, 330, (170, 180, 196)); mount(3300, HOR, 900, 390, (176, 182, 194)); mount(1500, HOR, 620, 250, (186, 192, 196))
mount(2600, HOR, 640, 280, (182, 190, 198)); mount(2060, HOR, 380, 170, (196, 200, 200))
# sun
sx, sy = 3360, 330
for i in range(20):
    a = i * 2 * math.pi / 20
    r1, r2 = 84, (150 if i % 2 == 0 else 120)
    wall.poly([(sx + r1 * math.cos(a - .08), sy + r1 * math.sin(a - .08)), (sx + r2 * math.cos(a), sy + r2 * math.sin(a)),
               (sx + r1 * math.cos(a + .08), sy + r1 * math.sin(a + .08))], GOLD, edge=(150, 104, 50), ew=1.6, ink=False)
wall.disc(sx, sy, 80, (236, 196, 100), edge=(150, 104, 50), ew=3)

L = 1640.0
def xc(y):
    return 2048 + 95 * math.sin((y - HOR) / 380.0) + 40 * math.sin((y - HOR) / 150.0 + 1)
def rw(y):
    return 34 + 64 * (y - HOR) / (CAP - HOR)

ys = [HOR + (250 if N <= 10 else 170) + i * (CAP - HOR - (420 if N <= 10 else 300)) / max(1, N - 1) for i in range(N)]
dyr = (ys[1] - ys[0]) if N > 1 else 400
# terraces
bounds = [HOR] + [(ys[i] + ys[i + 1]) / 2 + 70 for i in range(N - 1)] + [CAP]
for i in range(N):
    wall.poly([(X0, bounds[i]), (X1, bounds[i]), (X1, bounds[i + 1]), (X0, bounds[i + 1])], LANDS[i % 4], ew=0)
    if i:
        # a hedge line between terraces
        pts = [(x, bounds[i] + 8 * math.sin(x / 90.0 + i)) for x in np.linspace(X0, X1, 80)]
        wall.line(pts, (120, 140, 100), 5)
# furrows
fr = np.random.default_rng(5)
for i in range(N):
    for j in range(7):
        x = fr.uniform(X0 + 100, X1 - 400); y = fr.uniform(bounds[i] + 30, bounds[i + 1] - 60)
        if abs(x + 150 - xc(y)) < 330: continue
        c = mix(LANDS[i % 4], (150, 150, 100), 0.35)
        for m in range(6):
            wall.line([(x + m * 30, y), (x + m * 30 + 190, y - 26)], c, 2.2)

# river
yy_ = np.linspace(HOR - 6, CAP, 200)
leftb = [(xc(y) - rw(y), y) for y in yy_]; rightb = [(xc(y) + rw(y), y) for y in yy_]
wall.poly(leftb + rightb[::-1], WATER, ew=3)
for m in range(60):
    y = fr.uniform(HOR + 20, CAP - 10); x = xc(y) + fr.uniform(-0.6, 0.6) * rw(y)
    wall.line([(x - 16, y), (x - 5, y - 5), (x + 6, y), (x + 16, y - 4)], WATER_L, 2.4)

def cypress(x, y, h, col=(104, 128, 96)):
    wall.line([(x, y), (x, y - h * 0.2)], (90, 66, 50), 4)
    pts = [(x + 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(0, math.pi, 12)]
    pts += [(x - 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(math.pi, 0, 12)]
    wall.poly(pts, col, ew=1.8, ink=False)

def tower(x, y, s, seed):
    """base centre (x, y); returns the top"""
    r = np.random.default_rng(seed)
    w = 62 * s; h = 150 * s * r.uniform(0.9, 1.15)
    col = [(236, 222, 200), (232, 208, 190), (226, 214, 204)][r.integers(3)]
    side = mix(col, (120, 100, 112), 0.36)
    wall.poly([(x + w / 2, y), (x + w / 2 + 18 * s, y - 10 * s), (x + w / 2 + 18 * s, y - h - 10 * s), (x + w / 2, y - h)], side)
    wall.poly([(x - w / 2, y), (x + w / 2, y), (x + w / 2, y - h), (x - w / 2, y - h)], col)
    wall.arch(x, y - h + 62 * s, 26 * s, 42 * s, DARKWIN, ew=1.6)
    wall.disc(x, y - h + 40 * s, 8 * s, GOLD, edge=(120, 84, 40), ew=1.2)
    wall.arch(x, y, 20 * s, 34 * s, DARKWIN, ew=1.6)
    wall.poly([(x - w / 2 - 6, y - h), (x + w / 2 + 6, y - h), (x + 9 * s, y - h - 52 * s)], (192, 104, 74))
    wall.poly([(x + w / 2 + 6, y - h), (x + w / 2 + 18 * s + 6, y - h - 10 * s), (x + 9 * s, y - h - 52 * s)], (160, 84, 66))
    top = (x + 9 * s, y - h - 52 * s)
    wall.line([top, (top[0], top[1] - 40 * s)], (90, 60, 50), 3)
    wall.poly([(top[0], top[1] - 40 * s), (top[0] + 36 * s, top[1] - 30 * s), (top[0], top[1] - 18 * s)], RED, ew=1.6, ink=False)
    return top

for i, r in enumerate(rows):
    y = ys[i] + 60
    s = (0.90 + 0.30 * i / max(1, N - 1)) * min(1.0, 7.4 / N)
    if N > 10:
        y -= 20
    c = xc(y)
    # the road = the two streets, with a small stone bridge, and milestones every tenth of a street
    wall.line([(X0, y + 10), (c - rw(y) - 4, y + 10)], (238, 226, 196), 15)
    wall.line([(c + rw(y) + 4, y + 10), (X1, y + 10)], (238, 226, 196), 15)
    wall.poly([(c - rw(y) - 14, y + 20), (c - rw(y) - 14, y), (c, y - 16), (c + rw(y) + 14, y), (c + rw(y) + 14, y + 20)], (226, 214, 196), ew=2.4)
    wall.arch(c, y + 20, rw(y) * 1.1, rw(y) * 0.62 + 6, WATER, ew=2)
    for m in range(1, 10):
        for sgn in (-1, 1):
            mx = c + sgn * L * m / 10
            if abs(mx - c) > rw(y) + 30:
                wall.poly([(mx - 7, y + 4), (mx + 7, y + 4), (mx + 7, y - 16), (mx - 7, y - 16)], LIME, ew=1.6, ink=False)
    fs = 46 if N <= 10 else 40
    xs_t = []
    if r["towers"]:
        (ga, va), (gb, vb) = r["towers"]
        xa = c + ga * L; xb = c + gb * L
        xs_t = [xa, xb]
        ta = tower(xa, y, s, va); tb = tower(xb, y, s, vb)
        Ld = tb[0] - ta[0]
        pts = [(ta[0] + Ld * t, ta[1] + (tb[1] - ta[1]) * t + 0.035 * abs(Ld) * 4 * t * (1 - t)) for t in np.linspace(0, 1, 60)]
        wall.line(pts, (120, 30, 28), 8.5)
        wall.line(pts, RED, 5.6)
        close_together = abs(xb - xa) < 420
        for k_, (xt, val) in enumerate(((xa, va), (xb, vb))):
            away = 1 if xt > c else -1
            if abs(xt - c) < 190:                       # next to the water: write on the land side
                wall.text(xt + away * 60, y + 62, format(val, ","), fs, INK, font=SERIF_B, anchor="lm" if away > 0 else "rm")
            elif close_together and k_ == 0:
                wall.text(xt - 60, y + 62, format(val, ","), fs, INK, font=SERIF_B, anchor="rm")
            else:
                wall.text(xt, y + (62 if N <= 10 else 50), format(val, ","), fs, INK, font=SERIF_B)
    if MODE == "near":
        wall.text(X0 + 40, y - 70, r["left"], fs, INK, font=SERIF_I, anchor="lm")
        wall.text(X1 - 40, y - 70, r["right"], fs, INK, font=SERIF_I, anchor="rm")
    else:                       # the right bank is empty here: the name of the town goes on it
        wall.text(c + L * 0.52, y - (62 if N <= 10 else 50), r["left"], 58 if N <= 10 else 50, INK, font=SERIF_B)
    for m in range(7):
        tx = fr.uniform(X0 + 420, X1 - 420)
        if MODE != "near" and abs(tx - (c + L * 0.52)) < 430:
            continue
        if min([abs(tx - c)] + [abs(tx - x) for x in xs_t]) > 170:
            if m % 3 == 2:      # a haystack
                hs = fr.uniform(26, 36) * s
                wall.poly([(tx - hs, y - 2), (tx + hs, y - 2), (tx + hs * 0.8, y - hs * 1.1), (tx, y - hs * 1.9), (tx - hs * 0.8, y - hs * 1.1)], (232, 200, 120), ew=1.8, ink=False)
            else:
                cypress(tx, y - 4, fr.uniform(70, 110) * s)
    if r.get("note"):
        wall.text(c - L * 0.5, y - (110 * s if N <= 10 else 52), r["note"], fs + 4, INK, font=SERIF_I)

# caption
wall.poly([(X0, CAP), (X1, CAP), (X1, Y1), (X0, Y1)], (236, 226, 204), ew=3)
wall.line([(X0 + 30, CAP + 22), (X1 - 30, CAP + 22)], (150, 70, 54), 3)
wall.line([(X0 + 30, Y1 - 22), (X1 - 30, Y1 - 22)], (150, 70, 54), 3)
WORDS = {1: "ONE", 2: "TWO", 3: "THREE", 4: "FOUR", 5: "FIVE", 6: "SIX", 7: "SEVEN", 8: "EIGHT", 9: "NINE", 10: "TEN", 11: "ELEVEN", 12: "TWELVE"}
if MODE == "near":
    num = WORDS.get(N, str(N))
    if not same:
        title = f"{num} CORDS SHORT ENOUGH FOR ONE STREET, AND EVERY ONE CROSSES THE WATER"
    else:
        title = f"{num} CORDS SHORT ENOUGH FOR ONE STREET, AND {WORDS.get(len(same), len(same))} ON ONE BANK"
    lines = ["Each terrace is two neighbouring streets, each drawn one street long (white stones every tenth); the river is the boundary between them.",
             "Red cords are all the pseudoprimes pq, among the primes below %s, whose factors stand less than one street apart." % format(2 ** int(math.ceil(math.log2(D["limit"]))), ","),
             "A cord lying on one bank is what a counterexample looks like.   Had the river run at random, all of these would cross about %d times in 100.   (MathOverflow 518397)" % round(100 * D["dodge"])]
else:
    title = f"IN {WORDS.get(nfail, nfail)} OF THE {WORDS.get(N - 1, N - 1)} NEIGHBOURING TOWNS A CORD LIES ON ONE BANK"
    lines = ["The same town with a in place of 2: the bell of p tolls every ord(a mod p) beats.   Each terrace is one base; the river is the end of the street.",
             "Where two vouching bells share a street among the first 20,161, the first such street is drawn: its determinant is 0, and the conjecture fails for that base.",
             "Base 2, the question's own, is the top terrace: nothing yet.   Base 8 inherits base 2's near misses and adds seven of its own, none on one bank.   (MathOverflow 518397)"]
wall.text(2048, CAP + 88, title, 60, INK, font=SERIF, spacing=0.08)
for li, tx in enumerate(lines):
    wall.text(2048, CAP + 178 + 70 * li, tx, 50, INK, font=SERIF_I)
cosmati_band(wall, 40, 40, 4056, 4056, 110, ((186, 70, 54), (86, 118, 160), GOLD, (84, 52, 44)))
arr = wall.age(losses=3, cracks=6, seed=31, loss_seeds=[(0.06, 0.09, 0.035), (0.60, 0.115, 0.024), (0.972, 0.958, 0.02)])
Image.fromarray(arr).save(out)
print("saved", out)
