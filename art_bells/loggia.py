"""loggia.py — fresco: 'Two Bells That Vouch for Each Other' (the lemma).

A palace front with three arcades.  In each arcade one arch = one turn of the faster bell
(its period is ord_q(2) beats); the slower bell hangs in the arches where it tolls as well.
A red banner marks each bell's own hour, p - 1.
  attic   : 7 (every 3) and 13 (every 12)    hours 6, 12    -> only 12 has both: a one-sided word
  middle  : 31 (every 5) and 11 (every 10)   hours 30, 10   -> both: 341 = 11*31 is a pseudoprime
  ground  : 73 (every 9) and 109 (every 36)  hours 72, 108  -> both: 7957 = 73*109 is a pseudoprime

usage: python3 loggia.py W out.png
"""
import sys, math
import numpy as np
from PIL import Image
from fresco import Wall, mix, cosmati_band, CONTOUR, SERIF, SERIF_B, SERIF_I

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
out = sys.argv[2] if len(sys.argv) > 2 else "loggia_proof.png"

def order2(p):
    e = 1; x = 2
    while x != 1:
        x = x * 2 % p; e += 1
    return e

def roman(n):
    out = ""
    for v, s in ((100, "C"), (90, "XC"), (50, "L"), (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")):
        while n >= v:
            out += s; n -= v
    return out

RED = (196, 52, 40); GOLD = (224, 180, 84); GOLD_D = (150, 104, 50); LIME = (244, 238, 222)
NIGHT = (70, 92, 132); NIGHT_D = (52, 66, 100)
PINK = (228, 184, 160); CREAM = (238, 226, 202); STONE = (222, 210, 192); ROOF = (190, 102, 72)
INK = (92, 44, 36)

wall = Wall(W, ss=2, seed=9)
X0, Y0, X1, Y1 = 150, 150, 3946, 3946
CAP = 3560
S = wall.S; k = wall.k
sky = np.zeros((S, S, 3), np.float32)
t = np.clip((np.arange(S) / k - Y0) / 3000.0, 0, 1)[:, None, None] ** 0.9
sky[:] = np.array((120, 150, 186), np.float32) * (1 - t) + np.array((226, 214, 190), np.float32) * t
wall.img.paste(Image.fromarray(sky.astype(np.uint8)), (0, 0)); del sky

def bell(cx, top, r, col=GOLD, rope=(96, 76, 60), ropew=3, own=False):
    """hangs from (cx, top); r = half-height of the bell"""
    y = top + r * 1.3
    wall.line([(cx, top - r * 0.2), (cx, y - r)], RED if own else rope, 5 if own else ropew)
    pts = [(-0.24, -1), (0.24, -1), (0.46, -0.25), (0.74, 0.34), (0.86, 0.52), (-0.86, 0.52), (-0.74, 0.34), (-0.46, -0.25)]
    wall.poly([(cx + a * r, y + b * r) for a, b in pts], col, edge=GOLD_D, ew=2.4, ink=True)
    wall.line([(cx - 0.55 * r, y + 0.2 * r), (cx + 0.55 * r, y + 0.2 * r)], GOLD_D, 1.8)
    wall.line([(cx - 0.3 * r, y - 0.62 * r), (cx - 0.5 * r, y + 0.1 * r)], mix(col, (255, 250, 230), 0.6), 4)
    wall.disc(cx, y + 0.66 * r, 0.15 * r, GOLD_D, edge=None)

def arcade(xa, xb, ytop, ybot, n, fast, slow, wallcol, label):
    """n arches between xa and xb; opening from ybot up to ytop"""
    df = order2(fast); ds = order2(slow)
    assert n * df == max(fast, slow) - 1 and ds % df == 0
    wd = (xb - xa) / n
    pier = wd * 0.16
    wall.poly([(xa - 40, ytop - 120), (xb + 40, ytop - 120), (xb + 40, ybot + 150), (xa - 40, ybot + 150)], wallcol)
    for i in range(n):
        cx = xa + (i + .5) * wd
        ow = wd - pier
        r = ow / 2
        hour = (i + 1) * df
        # opening
        pts = [(cx - r, ybot), (cx - r, ytop + r)] + [(cx - r * math.cos(a), ytop + r - r * math.sin(a)) for a in np.linspace(0, math.pi, 26)[1:-1]] + [(cx + r, ytop + r), (cx + r, ybot)]
        wall.poly(pts, NIGHT, ew=3.2)
        # depth: a darker reveal on the left
        pts2 = [(cx - r, ybot), (cx - r, ytop + r)] + [(cx - r * math.cos(a), ytop + r - r * math.sin(a)) for a in np.linspace(0, math.pi * 0.5, 14)[1:]] + \
               [(cx + r * 0.16 - r * math.cos(a) * 0.84 - r * 0.16 + r * 0.16, ytop + r - r * math.sin(a) + 0 * a) for a in np.linspace(math.pi * 0.5, 0, 14)] + [(cx - r * 0.84 + r * 0.16, ybot)]
        wall.poly([(cx - r, ybot), (cx - r, ytop + r), (cx - r * 0.80, ytop + r * 1.05), (cx - r * 0.80, ybot)], NIGHT_D, edge=None)
        # striped voussoirs
        m = 13
        for j in range(m):
            a0 = math.pi * j / m; a1 = math.pi * (j + 1) / m
            ro = r + pier * 0.42
            col = LIME if j % 2 == 0 else (206, 150, 130)
            wall.poly([(cx - r * math.cos(a0), ytop + r - r * math.sin(a0)), (cx - ro * math.cos(a0), ytop + r - ro * math.sin(a0)),
                       (cx - ro * math.cos(a1), ytop + r - ro * math.sin(a1)), (cx - r * math.cos(a1), ytop + r - r * math.sin(a1))], col, ew=1.6, ink=False)
        # bells: fast bell in every arch, slow bell where it tolls too
        both = hour % ds == 0
        own_fast = hour == fast - 1
        own_slow = hour == slow - 1
        if r > 150:
            br = r * 0.40
            if both:
                bell(cx - r * 0.42, ytop + r * 0.50, br * 0.72, own=own_fast)
                bell(cx + r * 0.34, ytop + r * 0.24, br * 1.08, col=(214, 160, 70), own=own_slow)
            else:
                bell(cx, ytop + r * 0.30, br * 0.72, own=own_fast)
        else:                      # narrow arch: stack them
            br = r * 0.62
            bell(cx, ytop + r * 0.34, br * 0.72, own=own_fast)
            if both:
                bell(cx, ytop + r * 0.34 + br * 2.1, br * 1.08, col=(214, 160, 70), own=own_slow)
        # balustrade
        wall.poly([(cx - r, ybot), (cx + r, ybot), (cx + r, ybot - (ybot - ytop) * 0.14), (cx - r, ybot - (ybot - ytop) * 0.14)], CREAM, ew=2.4)
        nb = max(3, int(ow / 46))
        for j in range(nb):
            bx = cx - r + ow * (j + .5) / nb
            wall.line([(bx, ybot - 4), (bx, ybot - (ybot - ytop) * 0.14 + 4)], (176, 150, 130), 5)
        # the hour, on the sill; a red banner on a bell's own hour
        fs = min(wd * 0.22, 92)
        if own_fast or own_slow:
            bw = min(ow * 0.78, fs * 3.4); bh = fs * 1.9
            wall.poly([(cx - bw / 2, ybot - 6), (cx + bw / 2, ybot - 6), (cx + bw / 2, ybot + bh), (cx, ybot + bh - fs * 0.5), (cx - bw / 2, ybot + bh)], RED, edge=(120, 30, 28), ew=2.4)
            wall.text(cx, ybot + bh * 0.42, roman(hour), fs * 0.92, LIME, font=SERIF_B)
        else:
            wall.text(cx, ybot + fs * 0.85, roman(hour), fs * 0.8, INK, font=SERIF)
    # piers / columns in front
    for i in range(n + 1):
        px = xa + i * wd
        wall.poly([(px - pier / 2, ybot), (px + pier / 2, ybot), (px + pier / 2, ytop + (wd - pier) / 2), (px - pier / 2, ytop + (wd - pier) / 2)], LIME, ew=2.6)
        wall.poly([(px - pier * 0.2, ybot - 3), (px + pier * 0.5 - 3, ybot - 3), (px + pier * 0.5 - 3, ytop + (wd - pier) / 2 + 3), (px - pier * 0.2, ytop + (wd - pier) / 2 + 3)],
                  (224, 214, 200), edge=None)
        wall.poly([(px - pier * 0.75, ytop + (wd - pier) / 2), (px + pier * 0.75, ytop + (wd - pier) / 2), (px + pier * 0.6, ytop + (wd - pier) / 2 + pier * 0.35), (px - pier * 0.6, ytop + (wd - pier) / 2 + pier * 0.35)], CREAM, ew=2.2)
    # cornice above, and the label tablet
    wall.poly([(xa - 70, ytop - 120), (xb + 70, ytop - 120), (xb + 55, ytop - 78), (xa - 55, ytop - 78)], CREAM, ew=2.6)
    return label

# ground line / piazza
GY = 3330
wall.poly([(X0, GY + 150), (X1, GY + 150), (X1, CAP), (X0, CAP)], (214, 196, 160), ew=0)
for i in range(-14, 15):       # paving in perspective
    xa = 2048 + i * 150; xb = 2048 + i * 330
    wall.line([(xa, GY + 150), (xb, CAP)], (176, 150, 120), 2.2)
for j, yy in enumerate([GY + 172, GY + 200, CAP - 20]):
    wall.line([(X0, yy), (X1, yy)], (176, 150, 120), 2.2)

# the palace: three storeys
XA, XB = 400, 3696
# roof of the attic
AX0, AX1 = 1128, 2968
wall.poly([(AX0 - 110, 640), (AX1 + 110, 640), (AX1 - 60, 470), (AX0 + 60, 470)], ROOF, ew=3)
for i in range(1, 30):
    xa = AX0 - 110 + (AX1 - AX0 + 220) * i / 30
    xb = AX0 + 60 + (AX1 - AX0 - 120) * i / 30
    wall.line([(xa, 636), (xb, 474)], mix(ROOF, (110, 50, 40), 0.5), 2)
arcade(AX0, AX1, 800, 1330, 4, 7, 13, (232, 206, 164), "7 · 13")
# side roofs of the main block
wall.poly([(XA - 110, 1500), (AX0 - 40, 1500), (AX0 - 40, 1380), (XA + 60, 1380)], ROOF, ew=3)
wall.poly([(AX1 + 40, 1500), (XB + 110, 1500), (XB - 60, 1380), (AX1 + 40, 1380)], ROOF, ew=3)
for i in range(1, 14):
    for (a0, a1, b0, b1) in ((XA - 110, AX0 - 40, XA + 60, AX0 - 40), (AX1 + 40, XB + 110, AX1 + 40, XB - 60)):
        wall.line([(a0 + (a1 - a0) * i / 14, 1497), (b0 + (b1 - b0) * i / 14, 1383)], mix(ROOF, (110, 50, 40), 0.5), 2)
arcade(XA, XB, 1640, 2330, 6, 31, 11, PINK, "11 · 31")
arcade(XA, XB, 2700, GY, 12, 73, 109, (226, 200, 170), "73 · 109")
# tablets with the names
def tablet(cx, cy, s1, s2, w=560):
    wall.poly([(cx - w / 2, cy - 62), (cx + w / 2, cy - 62), (cx + w / 2, cy + 62), (cx - w / 2, cy + 62)], LIME, edge=(150, 70, 54), ew=3)
    wall.text(cx, cy - 4, s1, 70, INK, font=SERIF)
tablet(2048, 705, "7  ·  13", "")
tablet(2048, 1555, "11  ·  31  =  341", "", 760)
tablet(2048, 2560, "73  ·  109  =  7957", "", 820)
# two cypresses and a low wall to give the square a place
def cypress(x, y, h, col=(104, 128, 96)):
    wall.line([(x, y), (x, y - h * 0.2)], (90, 66, 50), 6)
    pts = [(x + 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(0, math.pi, 14)]
    pts += [(x - 0.15 * h * math.sin(t) * (0.35 + 0.65 * math.sin(t)), y - h * 0.15 - h * 0.85 * t / math.pi) for t in np.linspace(math.pi, 0, 14)]
    wall.poly(pts, col, ew=2.4, ink=False)
cypress(640, 1380, 620); cypress(860, 1385, 430); cypress(3330, 1385, 520); cypress(3520, 1380, 700)
# three people in the square, for scale (none of them red)
def person(x, y, h, robe, hood=None):
    wall.poly([(x - 0.24 * h, y), (x + 0.24 * h, y), (x + 0.13 * h, y - 0.70 * h), (x - 0.13 * h, y - 0.70 * h)], robe, ew=2.2, ink=False)
    wall.disc(x, y - 0.80 * h, 0.125 * h, hood if hood else (228, 194, 164), edge=CONTOUR, ew=2)
    wall.line([(x - 0.13 * h, y - 0.52 * h), (x + 0.2 * h, y - 0.36 * h)], mix(robe, (60, 50, 60), 0.35), 2.6)
person(900, 3545, 120, (96, 124, 160)); person(1010, 3550, 112, (206, 172, 96), hood=(236, 228, 208)); person(3150, 3548, 118, (128, 150, 110))
# sun
sx, sy = 560, 520
for i in range(20):
    a = i * 2 * math.pi / 20
    r1, r2 = 104, (190 if i % 2 == 0 else 150)
    wall.poly([(sx + r1 * math.cos(a - .08), sy + r1 * math.sin(a - .08)), (sx + r2 * math.cos(a), sy + r2 * math.sin(a)),
               (sx + r1 * math.cos(a + .08), sy + r1 * math.sin(a + .08))], GOLD, edge=GOLD_D, ew=1.6, ink=False)
wall.disc(sx, sy, 98, (236, 196, 100), edge=GOLD_D, ew=3)

# caption
wall.poly([(X0, CAP), (X1, CAP), (X1, Y1), (X0, Y1)], (236, 226, 204), ew=3)
wall.line([(X0 + 30, CAP + 22), (X1 - 30, CAP + 22)], (150, 70, 54), 3)
wall.line([(X0 + 30, Y1 - 22), (X1 - 30, Y1 - 22)], (150, 70, 54), 3)
wall.text(2048, CAP + 92, "TWO BELLS THAT VOUCH FOR EACH OTHER", 84, INK, font=SERIF, spacing=0.10)
wall.text(2048, CAP + 190, "One arch is one turn of the small bell; the large bell hangs wherever it tolls too.  A red banner is a bell's own hour, p − 1.", 56, INK, font=SERIF_I)
wall.text(2048, CAP + 262, "Above, 7 and 13 share only one red hour: a one-sided word.  Below, both pairs share both: 341 and 7957 pass Fermat's test,", 56, INK, font=SERIF_I)
wall.text(2048, CAP + 334, "and the seven primes 11, 13, … , 31, like the nine primes 73, 79, … , 109, have determinant 0   (MathOverflow 518397).", 56, INK, font=SERIF_I)
cosmati_band(wall, 40, 40, 4056, 4056, 110, ((186, 70, 54), (86, 118, 160), GOLD, (84, 52, 44)))
arr = wall.age(losses=3, cracks=6, seed=12, loss_seeds=[(0.95, 0.10, 0.04), (0.955, 0.52, 0.028), (0.035, 0.80, 0.025)])
Image.fromarray(arr).save(out)
print("saved", out)
