"""EVERY SHELL GOES UP GOLD -- a time exposure of fifteen fireworks.

Each shell is the complete game tree of the subtractive Euclid game (MO 401753) from one
non-empty subset of {1, 2, 4, 8}.  A star is a position; where it burns out it bursts into
one star for every legal move.  GOLD star = the player who has to move there loses.
CRIMSON / MAGENTA / VIOLET star = the player to move wins, with exactly 1 / 2 / 3+ winning moves.
So: a gold star throws only non-gold stars; every non-gold star throws at least one gold one.
The rising comet is the starting position itself -- and all fifteen comets are gold.
"""
import sys, math, functools
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter
sys.path.insert(0, 'math_box')
from euclid import win, moves
from exposure import Plate, blur, noise, reflect

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 7
OUT = sys.argv[3] if len(sys.argv) > 3 else 'proto_finale.png'
H = W; K = W / 4096.0
rng = np.random.default_rng(SEED)
HOR = 3120                       # water line (4096 units)

GOLD = np.array([1.00, 0.60, 0.16]); CRIM = np.array([1.00, 0.07, 0.08])
MAGE = np.array([1.00, 0.12, 0.62]); VIOL = np.array([0.42, 0.24, 1.00]); WHITE = np.array([1.0, 0.92, 0.75])

@functools.lru_cache(None)
def height(pos):
    ms = moves(pos)
    return 1 + max(height(m) for m in ms) if ms else 0
@functools.lru_cache(None)
def kids(pos): return tuple(sorted(moves(pos)))
@functools.lru_cache(None)
def colour_id(pos):
    if not win(pos): return 0
    nw = sum(1 for m in kids(pos) if not win(m))
    return min(nw, 3)
COLS = np.stack([GOLD, CRIM, MAGE, VIOL])

def frame(d):
    a = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(d, a); u /= np.linalg.norm(u); v = np.cross(d, u)
    return u, v
GA = math.pi * (3 - math.sqrt(5))
def child_dirs(d, m, root=False):
    roll = rng.uniform(0, 2 * math.pi)
    if root:
        if m == 1: th = [0.0]
        elif m <= 3: th = [math.radians(90)] * m
        else: th = [math.acos(1 - (2 * j + 1) / m) for j in range(m)]
        ph = [roll + (2 * math.pi * j / m if m <= 3 else GA * j) for j in range(m)]
    elif m == 1: th = [math.radians(rng.uniform(38, 52))]; ph = [roll]
    elif m <= 3: th = [math.radians(44 + 4 * rng.standard_normal())] * m; ph = [roll + 2 * math.pi * j / m for j in range(m)]
    else:
        cmax = math.cos(math.radians(78))
        th = [math.acos(1 - (j + 0.5) / m * (1 - cmax)) for j in range(m)]; ph = [roll + GA * j for j in range(m)]
    u, v = frame(d)
    return [math.cos(t) * d + math.sin(t) * (math.cos(p) * u + math.sin(p) * v) for t, p in zip(th, ph)]

def shell(plate, start, cx, cy, R0, launch_x, rho=0.66, droop=0.10, gain=1.0, tilt=None):
    """lay the whole game tree of `start`; returns number of stars"""
    # view direction for the root: for 3-rings, tilt the ring plane so it reads as an ellipse
    d0 = np.array([0.0, -0.35, 1.0]) if tilt is None else np.array(tilt, float)
    d0 /= np.linalg.norm(d0)
    hroot = max(height(start), 1)
    # level 0 = the comet: from the launch barge to the burst point
    n = int(900 * K) + 50
    s = np.linspace(0, 1, n)
    sway = 26 * math.sin(rng.uniform(0, 6))
    x = launch_x + (cx - launch_x) * s ** 0.8 + sway * np.sin(3.0 * s + rng.uniform(0, 6)) * (1 - s)
    y = HOR - 30 + (cy - (HOR - 30)) * (1 - (1 - s) ** 1.7)          # decelerating climb: slow (bright) at the top
    spark = gaussian_filter(0.55 + 0.9 * rng.random(n) ** 3, 2.0)
    c = COLS[colour_id(start)]
    plate.trail(x * K, y * K, c[None, :] * (spark * (0.05 + 0.95 * s ** 2.4))[:, None], w=1, gain=gain * 2.2 * (abs(cy - HOR) * K / n))
    count = 1
    if not kids(start):                      # a singleton: no move, the comet just ends in a point of glitter
        plate.lamp([cx * K], [cy * K], WHITE, gain=gain * 22)
        return count
    plate.lamp([cx * K], [cy * K], WHITE, gain=gain * 30)
    # breadth first
    P = [start]; O = np.array([[0.0, 0.0, 0.0]]); D = d0[None, :]; R = np.array([R0]); level = 0
    first = True
    while P:
        nP = []; nO = []; nD = []; nR = []; nC = []
        for i, pos in enumerate(P):
            ks = kids(pos)
            if not ks: continue
            dirs = child_dirs(D[i], len(ks), root=first)
            hp = height(pos)
            for kpos, dd in zip(ks, dirs):
                nP.append(kpos); nO.append(O[i]); nD.append(dd)
                r = (R0 if first else R[i] * rho) * (0.70 + 0.30 * (height(kpos) + 1) / hp) * (1 + 0.05 * rng.standard_normal())
                nR.append(r); nC.append(colour_id(kpos))
        if not nP: break
        level += 1; first = False
        P = nP; O = np.array(nO); D = np.array(nD); R = np.array(nR); C = np.array(nC)
        count += len(P)
        # sample every star of this level, uniform in time; drag slows it (bright tip), gravity bends it
        npx = float(np.median(R)) * K
        ns = int(np.clip(npx * 1.5, 5, 700))
        s = (np.arange(ns) + 0.5) / ns
        u = (1 - np.exp(-2.6 * s)) / (1 - math.exp(-2.6))
        pts = O[:, None, :] + D[:, None, :] * (R[:, None] * u[None, :])[..., None]
        fall = droop * R[:, None] * s[None, :] ** 2
        X = (cx + pts[..., 0]) * K; Y = (cy - pts[..., 2] + fall) * K
        burn = (0.30 + 0.70 * (1 - s) ** 0.8)
        wcls = 2 if level <= 1 else (1 if level <= 4 else 0)
        g = gain * (R * K / ns) * np.clip(R / R0, 0, 1.2) ** 0.85 * (2.6 if wcls == 2 else (1.7 if wcls == 1 else 1.4))
        col = COLS[C][:, None, :] * (burn[None, :] * g[:, None])[..., None]
        if level <= 5:                        # crackle along the bigger trails
            col = col * (0.6 + 0.8 * rng.random(col.shape[:2]) ** 2)[..., None]
        plate.trail(X.ravel(), Y.ravel(), col.reshape(-1, 3), w=wcls)
        ends = O + D * R[:, None]
        ex = (cx + ends[:, 0]) * K; ey = (cy - ends[:, 2] + droop * R) * K
        leaf = np.array([len(kids(p)) == 0 for p in P])
        nk = np.array([len(kids(p)) for p in P])
        # glitter where a game ends, a white flash where a star bursts
        if leaf.any(): plate.lamp(ex[leaf], ey[leaf], np.tile(WHITE, (int(leaf.sum()), 1)) * (np.clip(R[leaf] / R0, 0, 1) ** 1.3)[:, None], gain=gain * R0 * K * 0.10)
        if (~leaf).any() and level <= 4:
            plate.lamp(ex[~leaf], ey[~leaf], WHITE, gain=gain * 0.035 * R[~leaf].mean() * K)
        O = ends.copy(); O[:, 2] -= droop * R
    return count

# ------------------------------------------------------------------ scene
plate = Plate(W, H)
yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
t = np.clip(yy / (HOR * K), 0, 1)
sky = np.stack([0.003 + 0.020 * t ** 4, 0.004 + 0.014 * t ** 4, 0.012 + 0.020 * t ** 3], -1).astype(np.float32)
sky *= (1 + 0.25 * noise(H, W, 700 * K, 3, 3))[..., None]
plate.bg += sky
# a few real stars high up
ns_ = 500
sx = rng.uniform(0, W, ns_); sy = rng.uniform(0, HOR * K * 0.8, ns_) ** 1.0
plate.trail(sx, sy, np.array([0.8, 0.85, 1.0])[None, :] * (0.02 + 0.25 * rng.random(ns_) ** 6)[:, None] * (1 - sy / (HOR * K))[:, None], w=0)

# the fifteen shells: (start, cx, cy, R0, launch_x, gain, droop)
SH = [((1, 2, 4, 8), 2060, 1300, 480, 2040, 1.00, 0.10),
      ((1, 4, 8),     880, 1060, 300, 1050, 0.95, 0.12),
      ((1, 2, 8),    3290,  930, 290, 3050, 0.95, 0.12),
      ((1, 2, 4),     560, 2330, 210,  700, 1.00, 0.14),
      ((2, 4, 8),    3560, 2240, 210, 3420, 1.00, 0.14),
      ((1, 8),       1280, 2560, 200, 1400, 1.10, 0.16),
      ((1, 4),       2880, 2540, 230, 2760, 1.10, 0.16),
      ((2, 8),       3860,  420, 200, 3700, 0.90, 0.16),
      ((1, 2),        250,  520, 200,  420, 0.90, 0.16),
      ((2, 4),       1990, 2760, 170, 1990, 1.00, 0.16),
      ((4, 8),       3900, 2800, 170, 3880, 1.00, 0.16),
      ((1,),          250, 2800,   0,  300, 0.8, 0), ((2,), 1010, 2880, 0, 1040, 0.8, 0),
      ((4,),         2420, 2900,   0, 2440, 0.8, 0), ((8,), 3340, 2850, 0, 3320, 0.8, 0)]
total = 0
for st, cx, cy, R0, lx, g, dr in SH:
    n = shell(plate, st, cx, cy, R0, lx, gain=g, droop=dr)
    total += n; print(st, n, flush=True)
print('stars', total)

# smoke: what the bursts light up, plus drifting older puffs
Lnow = plate.light()
sm = blur(Lnow, 110 * K) * (0.55 + 0.45 * noise(H, W, 260 * K, 11, 4))[..., None] * 0.14
sm += blur(Lnow, 380 * K) * 0.02
plate.bg += sm.astype(np.float32)

# far bank: a low skyline with a few windows, then the river
sk = Image.new('L', (W, H), 0); dr_ = ImageDraw.Draw(sk)
x = 0; r2 = np.random.default_rng(5)
while x < 4096:
    w_ = r2.integers(40, 170); h_ = int(r2.integers(20, 120) * (1.6 if r2.random() < 0.12 else 1))
    dr_.rectangle([x * K, (HOR - h_) * K, (x + w_) * K, HOR * K], fill=255)
    if r2.random() < 0.2: dr_.polygon([(x * K, (HOR - h_) * K), ((x + w_ / 2) * K, (HOR - h_ - w_ * 0.5) * K), ((x + w_) * K, (HOR - h_) * K)], fill=255)
    x += w_ + r2.integers(-8, 30)
# trees
for i in range(90):
    tx = r2.uniform(0, 4096); tr = r2.uniform(25, 70)
    dr_.ellipse([(tx - tr) * K, (HOR - 1.5 * tr) * K, (tx + tr) * K, (HOR + tr * 0.3) * K], fill=255)
skm = np.asarray(sk, np.float32) / 255
skm[int(HOR * K):] = 1
plate.occlude(skm, keep=0.0)
nwin = 420
wx = r2.uniform(0, 4096, nwin); wy = HOR - r2.uniform(6, 80, nwin)
ok = skm[np.clip((wy * K).astype(int), 0, H - 1), np.clip((wx * K).astype(int), 0, W - 1)] > 0.5
wc = np.where(r2.random(nwin)[:, None] < 0.75, np.array([1.0, 0.72, 0.35])[None, :], np.array([0.7, 0.85, 1.0])[None, :])
plate.trail(wx[ok] * K, wy[ok] * K, wc[ok] * (0.5 + 2.5 * r2.random(ok.sum()) ** 3)[:, None], w=1, gain=0.9)

# the river: mirror of everything above the water line
full = plate.bg + plate.light() + 0.30 * blur(plate.light(), 14 * K)
d = H - int(HOR * K)
refl = reflect(full, int(HOR * K), d, seed=4, shift=34 * K, vblur=11 * K, fade=0.85, tint=(0.85, 0.9, 1.0))
# vertical streaking: lights smear into columns on moving water
refl = 0.55 * refl + 0.45 * gaussian_filter(refl, (38 * K, 0.5, 0))
plate.bg[int(HOR * K):int(HOR * K) + refl.shape[0]] += refl
plate.bg[int(HOR * K):] += np.array([0.002, 0.003, 0.007], np.float32)

# the crowd on the near bank
S2 = 2
cr = Image.new('L', (W * S2, H * S2), 0); d2 = ImageDraw.Draw(cr)
r3 = np.random.default_rng(21)
def person(x, base, hgt, kind):
    k = K * S2; hr = hgt * 0.115
    hy = base - hgt + hr
    lean = r3.uniform(-0.06, 0.06) * hgt
    sh = hgt * 0.235                                     # shoulder half width
    # torso
    d2.polygon([((x - sh) * k, (hy + hr * 1.9) * k), ((x + sh) * k, (hy + hr * 1.9) * k), ((x + sh * 1.05) * k, (base + 50) * k), ((x - sh * 1.05) * k, (base + 50) * k)], fill=255)
    d2.ellipse([(x - sh) * k, (hy + hr * 1.05) * k, (x + sh) * k, (hy + hr * 2.9) * k], fill=255)
    d2.polygon([((x + lean * 0.6 - hr * 0.5) * k, (hy + hr * 0.4) * k), ((x + lean * 0.6 + hr * 0.5) * k, (hy + hr * 0.4) * k), ((x + hr * 0.95) * k, (hy + hr * 1.5) * k), ((x - hr * 0.95) * k, (hy + hr * 1.5) * k)], fill=255)
    hx = x + lean
    d2.ellipse([(hx - hr * 0.80) * k, (hy - hr) * k, (hx + hr * 0.80) * k, (hy + hr * 0.95) * k], fill=255)
    if kind == 'hat': d2.ellipse([(hx - hr * 1.5) * k, (hy - hr * 0.75) * k, (hx + hr * 1.5) * k, (hy - hr * 0.35) * k], fill=255); d2.ellipse([(hx - hr * 0.8) * k, (hy - hr * 1.5) * k, (hx + hr * 0.8) * k, (hy - hr * 0.3) * k], fill=255)
    if kind == 'bun': d2.ellipse([(hx - hr * 0.45) * k, (hy - hr * 1.55) * k, (hx + hr * 0.45) * k, (hy - hr * 0.7) * k], fill=255)
    if kind == 'long': d2.polygon([((hx - hr * 0.95) * k, hy * k), ((hx + hr * 0.95) * k, hy * k), ((hx + hr * 1.15) * k, (hy + hr * 2.6) * k), ((hx - hr * 1.15) * k, (hy + hr * 2.6) * k)], fill=255)
    def arm(side, ang, bend, phone=False):
        # upper arm from the shoulder, forearm bent
        L1 = hgt * 0.27; L2 = hgt * 0.25; wdt = hr * 0.50
        sx_, sy_ = x + side * sh * 0.86, hy + hr * 2.0
        ex_, ey_ = sx_ + side * L1 * math.sin(ang), sy_ - L1 * math.cos(ang)
        a2 = ang + bend
        fx_, fy_ = ex_ + side * L2 * math.sin(a2), ey_ - L2 * math.cos(a2)
        d2.line([(sx_ * k, sy_ * k), (ex_ * k, ey_ * k)], fill=255, width=int(wdt * 1.25 * k))
        d2.line([(ex_ * k, ey_ * k), (fx_ * k, fy_ * k)], fill=255, width=int(wdt * k))
        for (px_, py_, rr) in ((ex_, ey_, wdt * 0.62), (fx_, fy_, wdt * 0.6), (sx_, sy_, wdt * 0.7)):
            d2.ellipse([(px_ - rr) * k, (py_ - rr) * k, (px_ + rr) * k, (py_ + rr) * k], fill=255)
        return fx_, fy_
    out = None
    if kind == 'point': out = ('point',) + arm(r3.choice([-1, 1]), 0.55, -0.15)
    if kind == 'phone': out = ('phone',) + arm(1, 0.25, -0.5)
    if kind == 'cheer': arm(-1, 0.5, -0.3); arm(1, 0.5, -0.3)
    if kind == 'child':                                  # a child on the shoulders, arms out
        ch = hgt * 0.40; cyb = hy - hr * 0.2
        d2.ellipse([(hx - ch * 0.16) * k, (cyb - ch * 0.98) * k, (hx + ch * 0.16) * k, (cyb - ch * 0.66) * k], fill=255)
        d2.polygon([((hx - ch * 0.2) * k, (cyb - ch * 0.62) * k), ((hx + ch * 0.2) * k, (cyb - ch * 0.62) * k), ((hx + ch * 0.26) * k, cyb * k), ((hx - ch * 0.26) * k, cyb * k)], fill=255)
        d2.line([((hx - ch * 0.16) * k, (cyb - ch * 0.55) * k), ((hx - ch * 0.62) * k, (cyb - ch * 0.95) * k)], fill=255, width=int(ch * 0.09 * k))
        d2.line([((hx + ch * 0.16) * k, (cyb - ch * 0.55) * k), ((hx + ch * 0.5) * k, (cyb - ch * 1.05) * k)], fill=255, width=int(ch * 0.09 * k))
        # legs down the parent's chest, parent's hands holding the ankles
        for sd in (-1, 1):
            d2.line([((hx + sd * ch * 0.18) * k, (cyb - ch * 0.05) * k), ((x + sd * sh * 0.55) * k, (hy + hr * 2.6) * k)], fill=255, width=int(ch * 0.11 * k))
    return out
phones = []
# back row (smaller, further) then front row
xs_back = np.arange(-40, 4200, 150) + r3.uniform(-45, 45, 29)
for xb in xs_back:
    kind = r3.choice(['plain', 'plain', 'plain', 'hat', 'bun', 'long', 'point', 'phone', 'cheer', 'child'], p=[.2, .12, .1, .08, .08, .12, .08, .1, .05, .07])
    o = person(xb, 4190, r3.uniform(430, 520), kind)
    if o and o[0] == 'phone': phones.append(o[1:] + (26,))
xs_front = np.arange(60, 4200, 290) + r3.uniform(-70, 70, 15)
kinds_f = ['long', 'plain', 'child', 'hat', 'phone', 'plain', 'point', 'bun', 'plain', 'cheer', 'long', 'phone', 'plain', 'hat', 'plain']
for xf, kind in zip(xs_front, kinds_f):
    o = person(xf, 4330, r3.uniform(640, 780), kind)
    if o and o[0] == 'phone': phones.append(o[1:] + (44,))
crm = np.asarray(cr.resize((W, H), Image.LANCZOS), np.float32) / 255
# rim light on the tops of heads and shoulders from the sky
top = np.clip(crm - np.roll(crm, int(max(2, 5 * K)), axis=0), 0, 1)
skycol = blur(plate.light(), 500 * K)[: int(HOR * K)].mean((0, 1))
plate.occlude(crm, keep=0.0)
plate.bg += (gaussian_filter(top, 1.2 * K + 0.3)[..., None] * (skycol / (skycol.max() + 1e-9)) * 0.10).astype(np.float32)
for (px_, py_, sz) in phones:                             # each raised phone shows the sky it is pointed at
    w2 = sz * 0.55; h2 = sz
    x0, x1, y0, y1 = int((px_ - w2) * K), int((px_ + w2) * K), int((py_ - h2) * K), int((py_ + h2) * K)
    if x1 - x0 < 2 or y1 - y0 < 3 or y1 >= H or x0 < 0 or x1 >= W: continue
    thumb = Image.fromarray((np.clip(1 - np.exp(-3.0 * (plate.bg + Lnow)[: int(HOR * K)]), 0, 1) ** (1 / 2.2) * 255).astype(np.uint8)).resize((x1 - x0, y1 - y0), Image.BILINEAR)
    plate.bg[y0:y1, x0:x1] = (np.asarray(thumb, np.float32) / 255) ** 2.2 * 1.2 + 0.03

out = plate.develop(exposure=1.9, grain=0.010, seed=SEED, glare=(0.22, 0.10, 0.035, 0.012))
Plate.save(out, OUT)
print('saved', OUT)
