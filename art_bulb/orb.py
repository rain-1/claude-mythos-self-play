"""FIFTY-FIVE TURNS -- a light painter's orb on a beach, one exposure.

A lamp on a cord is swung in a vertical circle while the painter turns on the spot.
The two frequencies are in the ratio alpha = sqrt(5/3) = [1; 3, 2, 3, 2, ...] (MO 518521:
the ratio of the two focus frequencies sqrt5/2 and sqrt3/2): alpha swings per turn.
The trail is the curve  theta = 2 pi alpha t,  phi = 2 pi t  on a sphere, t = 0 .. 55 turns.
Colour is time, once round the hue wheel.  Brightness is dwell time.
Once per turn (phi = PHI0) the lamp flashes white: 55 flashes on one great circle, at phases
n alpha mod 1 -- because 55 is a continued-fraction denominator they have only two gap lengths.
71/55 is a convergent: after 55 turns the lamp is 0.0043 swing from where it began.
"""
import sys, math, colorsys
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter
from exposure import Plate, blur, noise

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
OUT = sys.argv[2] if len(sys.argv) > 2 else 'proto_orb.png'
NT = int(sys.argv[3]) if len(sys.argv) > 3 else 55
H = W * 3 // 4; K = W / 4096.0
ALPHA = math.sqrt(5 / 3)
PHI0 = math.radians(62)
# camera: pinhole, looking level; units metres
F = 5600.0; CX = 2260.0; HORY = 1215.0; HC = 1.30
DIST = 7.0; RAD = 1.0; ZC = 1.07                       # orb centre is DIST away, lamp clears the sand by 7 cm
def proj(X, Y, Z):
    return (CX + F * X / Y) * K, (HORY + F * (HC - Z) / Y) * K

def hsv(h, s=0.96, v=1.0):
    h = np.asarray(h) % 1.0
    i = np.floor(h * 6).astype(int) % 6; f = h * 6 - np.floor(h * 6)
    p = v * (1 - s); q = v * (1 - s * f); t_ = v * (1 - s * (1 - f)); vv = np.full_like(h, v)
    r = np.choose(i, [vv, q, p, p, t_, vv]); g = np.choose(i, [t_, vv, vv, q, p, p]); b = np.choose(i, [p, p, t_, vv, vv, q])
    return np.stack([r, g, b], -1)

rng = np.random.default_rng(3)
plate = Plate(W, H)
yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
hy = HORY * K
# ---- sky: blue hour, afterglow low on the right
t = np.clip(yy / hy, 0, 1)
glowx = np.exp(-((xx / K - 1500) / 1900.0) ** 2)
def skycol(t, glowx):
    top = np.array([0.006, 0.012, 0.040]); mid = np.array([0.018, 0.045, 0.105]); low = np.array([0.060, 0.090, 0.130])
    warm = np.array([0.62, 0.22, 0.05]); pink = np.array([0.26, 0.08, 0.12])
    a = np.clip(t / 0.62, 0, 1)[..., None] ** 1.3; b = np.clip((t - 0.62) / 0.38, 0, 1)[..., None] ** 1.5
    c = top * (1 - a) + mid * a
    c = c * (1 - b) + low * b
    c = c + pink * (np.exp(-((1 - t) / 0.20) ** 2) * (0.35 + 0.65 * glowx))[..., None]
    c = c + warm * (np.exp(-((1 - t) / 0.07) ** 2) * (0.25 + 0.75 * glowx))[..., None]
    return c
sky = skycol(t, glowx).astype(np.float32)
# thin cloud bars near the horizon, darker than the glow
cl = noise(H, W, 900 * K, 8, 4)
clb = np.clip(gaussian_filter(noise(H // 6 + 1, W, 500 * K, 9, 3), (1.0, 30 * K + 1)), -1, 1)
clb = np.repeat(clb, 6, axis=0)[:H]
band = np.exp(-((t - 0.90) / 0.07) ** 2) * np.clip(clb * 2.2 - 0.2, 0, 1)
sky *= (1 - 0.55 * band)[..., None]
sky *= (1 + 0.10 * cl)[..., None]
above = yy < hy
plate.bg += sky * above[..., None]
# ---- star trails: the same exposure (55 turns at 2.4 s = 132 s = 0.55 degrees of sky)
ns = 1000
polex, poley = 600.0, -2600.0                           # celestial pole, up and left, off the frame
sx = rng.uniform(-200, 4300, ns); sy = rng.uniform(0, HORY, ns)
mag = rng.random(ns) ** 9 * 1.6 + 0.03
ang = math.radians(0.55)
for i in range(ns):
    r = math.hypot(sx[i] - polex, sy[i] - poley); a0 = math.atan2(sy[i] - poley, sx[i] - polex)
    n = max(3, int(r * ang * K * 1.5))
    aa = a0 + np.linspace(0, ang, n)
    x = (polex + r * np.cos(aa)) * K; y = (poley + r * np.sin(aa)) * K
    fade = (1 - sy[i] / HORY) ** 1.2
    col = np.array([0.8, 0.88, 1.0]) if rng.random() < 0.8 else np.array([1.0, 0.8, 0.6])
    plate.trail(x, y, col, w=0, gain=mag[i] * fade * 0.5 / n * 9)
# ---- far shore: a headland on the left with a few lamps
hl = Image.new('L', (W, H), 0); dh = ImageDraw.Draw(hl)
pts = [(0, HORY)]
xs_ = np.linspace(0, 1500, 60)
prof = 95 * np.exp(-((xs_ - 250) / 520.0) ** 2) + 30 * np.exp(-((xs_ - 900) / 300.0) ** 2) + 6 * np.sin(xs_ / 37.0) * np.exp(-xs_ / 900)
for x_, p_ in zip(xs_, prof): pts.append((x_, HORY - max(p_ * (1 - x_ / 1500) ** 0.6, 0)))
pts.append((1500, HORY))
dh.polygon([(a * K, b * K) for a, b in pts], fill=255)
hlm = np.asarray(hl, np.float32) / 255
plate.occlude(hlm, keep=0.04)
lampx = np.array([140, 260, 330, 455, 610, 790, 1010]); lampy = HORY - np.array([22, 40, 30, 18, 12, 9, 5])
lampc = np.array([[1, .7, .35], [1, .75, .4], [.8, .9, 1], [1, .7, .35], [1, .3, .2], [1, .7, .4], [.5, 1, .7]])
plate.lamp(lampx * K, lampy * K, lampc, gain=1.4)

# ---- ground: sea to the shoreline, then wet sand; both mirror the sky
below = ~above
depth = F * HC / np.clip(yy / K - HORY, 1e-3, None)       # metres to the ground point on each row
tm = np.clip((2 * hy - yy) / hy, 0, 1)                  # mirrored sky row
mir = skycol(tm, glowx).astype(np.float32)
SHORE = 15.0
wet = np.clip((depth - 2.2) / 6.0, 0, 1) ** 0.7          # sand is wetter toward the water
tex = noise(H, W, 420 * K, 5, 4); tex2 = noise(H, W, 40 * K, 6, 3)
persp = np.clip((yy / K - HORY) / (H / K - HORY), 0.02, 1)
sand_refl = np.clip(0.32 + 0.45 * wet + 0.07 * tex, 0.05, 0.95)
sea_refl = 0.80
is_sea = depth > SHORE * (1 + 0.035 * np.sin(xx / K / 310.0) + 0.02 * tex)
refl = np.where(is_sea, sea_refl, sand_refl).astype(np.float32)
ground = mir * refl[..., None]
ground += np.where(is_sea, 0.0, 1.0)[..., None] * np.array([0.020, 0.016, 0.013], np.float32) * (1 + 0.25 * tex2)[..., None] * (1 - 0.6 * wet)[..., None]
# a pale line of foam at the shoreline, smeared by the exposure
foam = np.exp(-((depth - SHORE * (1 + 0.035 * np.sin(xx / K / 310.0) + 0.02 * tex)) / 0.5) ** 2)
ground += foam[..., None] * np.array([0.05, 0.06, 0.075], np.float32)
plate.bg += ground * below[..., None]
# reflected shore lamps
for x_, y_, c_ in zip(lampx, lampy, lampc):
    n = 160; ys = 2 * HORY - y_ + np.arange(n) * 1.3
    plate.trail((x_ + 3 * rng.standard_normal(n)) * K, ys * K, c_, w=2, gain=0.028 * np.exp(-np.arange(n) / 70.0).mean())

# ---- the orb
SUB = int(5200 * max(K, 0.35))                           # samples per turn
tt = (np.arange(NT * SUB) + 0.5) / SUB                   # time in turns, uniform
th = 2 * np.pi * ALPHA * tt; ph = 2 * np.pi * tt
X = RAD * np.sin(th) * np.cos(ph); Yd = RAD * np.sin(th) * np.sin(ph); Z = ZC - RAD * np.cos(th)
col = hsv(tt / NT + 0.0)
col = col / (0.35 + 0.65 * (0.30 * col[:, :1] + 0.59 * col[:, 1:2] + 0.11 * col[:, 2:3]) ** 0.5) * 0.8   # even out luminance a little
gain = 1.0 / max(K, 0.35) * K
far = Yd > 0
# ground light: the sand under the lamp (irradiance ~ h / d^3), on a coarse ground grid
gx = np.linspace(-3.2, 3.2, 150); gy = np.linspace(-3.4, 5.0, 150)
GX, GY = np.meshgrid(gx, gy)
E = np.zeros(GX.shape + (3,), np.float32)
step = max(1, len(tt) // 9000)
for j in range(0, len(tt), step * 300):
    sl = slice(j, j + step * 300, step)
    d2 = (GX[..., None] - X[sl]) ** 2 + (GY[..., None] - Yd[sl]) ** 2 + Z[sl] ** 2
    E += ((Z[sl] / d2 ** 1.5)[..., None] * col[sl][None, None, :, :]).sum(2).astype(np.float32)
E /= (len(tt) / step)
# resample E to the screen through the ground plane
gdep = depth; gX = (xx / K - CX) * gdep / F; gY = gdep - DIST
ui = (gX - gx[0]) / (gx[1] - gx[0]); vi = (gY - gy[0]) / (gy[1] - gy[0])
from scipy.ndimage import map_coordinates
pool = np.stack([map_coordinates(E[..., c], [vi, ui], order=1, mode='constant', cval=0) for c in range(3)], -1)
pool *= below[..., None]
plate.bg += (pool * 0.22 * (0.8 + 0.1 * tex2 + 0.1 * tex)[..., None]).astype(np.float32)

def lay(sel, pl, mirror=False, g=1.0, w=1):
    x, y = proj(X[sel], DIST + Yd[sel], -Z[sel] if mirror else Z[sel])
    pl.trail(x, y, col[sel], w=w, gain=gain * g)
# reflection in the wet sand first (its own plate so it can be roughened), far half then near half
rp = Plate(W, H)
lay(slice(None), rp, mirror=True, g=1.0, w=(2 if W >= 2048 else 1))
fl_n = np.arange(NT) + PHI0 / (2 * np.pi)                # the white flashes, once per turn
fth = 2 * np.pi * ALPHA * fl_n; fph = 2 * np.pi * fl_n
fX = RAD * np.sin(fth) * np.cos(fph); fY = RAD * np.sin(fth) * np.sin(fph); fZ = ZC - RAD * np.cos(fth)
x, y = proj(fX, DIST + fY, -fZ); rp.lamp(x, y, np.array([1.0, 0.97, 0.9]), gain=9)
R_ = rp.light()
R_ = 0.5 * gaussian_filter(R_, (7 * K, 1.2 * K, 0)) + 0.5 * gaussian_filter(R_, (26 * K, 2.5 * K, 0))
R_ += 0.25 * blur(R_, 40 * K)
plate.bg += (R_ * (sand_refl * (0.9 + 0.2 * tex2) * 1.5)[..., None] * below[..., None]).astype(np.float32)

lay(far, plate, w=(2 if W >= 2048 else 1), g=0.8)
# the painter: turning all the time, so a soft dark ghost with a rotational blur
S2 = 2; pm = Image.new('L', (W * S2, H * S2), 0); dp = ImageDraw.Draw(pm)
def P(Xm, Zm):
    a, b = proj(Xm, DIST, Zm); return (a * S2, b * S2)
def ell(Xm, Zm, rx, rz, fill=255):
    a = P(Xm - rx, Zm + rz); b = P(Xm + rx, Zm - rz); dp.ellipse([a[0], a[1], b[0], b[1]], fill=fill)
dp.polygon([P(-0.16, 0.0), P(-0.05, 0.0), P(-0.02, 0.86), P(0.02, 0.86), P(0.05, 0.0), P(0.16, 0.0), P(0.15, 0.95), P(0.19, 1.40), P(-0.19, 1.40), P(-0.15, 0.95)], fill=255)
ell(0, 1.38, 0.20, 0.09); ell(0, 1.50, 0.05, 0.08); ell(0, 1.64, 0.095, 0.115)
gm = np.asarray(pm.resize((W, H), Image.LANCZOS), np.float32) / 255
gm = gaussian_filter(gm, (3 * K, 9 * K))
plate.occlude(gm, keep=0.50)
lay(~far, plate, w=(2 if W >= 2048 else 1), g=1.15)
x, y = proj(fX, DIST + fY, fZ); plate.lamp(x, y, np.array([1.0, 0.97, 0.9]), gain=16)

# ---- someone sitting on the sand, watching (knees up, arms round them)
S2 = 2; wm = Image.new('L', (W * S2, H * S2), 0); dw = ImageDraw.Draw(wm)
WX, WD = -2.05, 5.7
def Q(Xm, Zm):
    a, b = proj(WX + Xm, WD, Zm); return (a * S2, b * S2)
def qell(Xm, Zm, rx, rz):
    a = Q(Xm - rx, Zm + rz); b = Q(Xm + rx, Zm - rz); dw.ellipse([a[0], a[1], b[0], b[1]], fill=255)
def qline(p0, p1, wd):
    a = Q(*p0); b = Q(*p1); wpx = int(wd * F / WD * K * S2)
    dw.line([a, b], fill=255, width=wpx)
    for p in (a, b): dw.ellipse([p[0] - wpx / 2, p[1] - wpx / 2, p[0] + wpx / 2, p[1] + wpx / 2], fill=255)
# seen from behind-left, facing the orb (to the right): hips at 0, back leaning forward, knees up
qell(0.0, 0.15, 0.23, 0.15)                               # hips
dw.polygon([Q(-0.21, 0.10), Q(0.20, 0.06), Q(0.40, 0.56), Q(0.30, 0.76), Q(0.10, 0.80), Q(-0.06, 0.62)], fill=255)   # back, leaning
qell(0.20, 0.66, 0.21, 0.135)                             # shoulders
qline((0.27, 0.74), (0.33, 0.84), 0.125)                  # neck
qell(0.365, 0.945, 0.098, 0.118)                          # head, tipped back to look up
qell(0.325, 0.975, 0.10, 0.105)                           # hair
dw.polygon([Q(0.25, 0.99), Q(0.31, 0.90), Q(0.16, 0.70), Q(0.11, 0.74)], fill=255)   # pony tail
qline((0.10, 0.15), (0.55, 0.52), 0.185)                  # thigh up to the knee
qline((0.55, 0.52), (0.74, 0.07), 0.13)                   # shin down to the foot
qline((0.74, 0.04), (0.90, 0.045), 0.085)                 # foot
qline((0.02, 0.13), (0.50, 0.44), 0.17)                   # the other thigh, a little lower
qline((0.50, 0.44), (0.64, 0.06), 0.12)
qline((0.26, 0.64), (0.52, 0.43), 0.11)                   # upper arm reaching to the knee
qline((0.52, 0.43), (0.66, 0.36), 0.095)                  # forearm round the shin
wmm = np.asarray(wm.resize((W, H), Image.LANCZOS), np.float32) / 255
# they are lit by the orb from the right: a thin coloured rim
rim = np.clip(wmm - np.roll(wmm, -int(max(2, 6 * K)), axis=1), 0, 1)
plate.occlude(wmm, keep=0.02)
plate.bg += (gaussian_filter(rim, 1.0 * K + 0.3)[..., None] * np.array([0.9, 0.5, 0.8], np.float32) * 0.16).astype(np.float32)
# their soft shadow / reflection on the wet sand: a darker smear below
out = plate.develop(exposure=1.35, grain=0.009, seed=2, glare=(0.20, 0.10, 0.06, 0.035))
Plate.save(out, OUT)
# numbers for the README
fr = np.sort((ALPHA * fl_n) % 1.0); gaps = np.diff(np.concatenate([fr, [fr[0] + 1]]))
print('turns', NT, 'gap lengths', sorted(set(np.round(gaps, 6))), 'closure', (NT * ALPHA) % 1.0)
print('saved', OUT)
