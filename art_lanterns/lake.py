"""Two Mirrors — every four-digit number as a floating lantern.
Raft coordinates: column = first two digits (10..99), row = last two digits reversed (00..99),
so the palindromes lie on the diagonal.  A lantern is lit iff the number is a sum of two palindromes."""
import sys, json, numpy as np
from lantern import Night, srgb, fbm, figure_mask, rim_light
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates
W = int(sys.argv[1]); out = sys.argv[2]; view = sys.argv[3] if len(sys.argv) > 3 else 'diag'
H = W * 5 // 8; S = W / 4096
info = json.load(open('math/pal4.json'))
N = Night(W, H, seed=7)
hor = 0.235 * H
# camera
ch = float(sys.argv[4]) if len(sys.argv) > 4 else 20.0
pitch = np.radians(float(sys.argv[5]) if len(sys.argv) > 5 else 14.0)
cam = np.array([-9.0, -15.0, ch]); f = 0.80 * W
fw = np.array([np.cos(pitch) / np.sqrt(2), np.cos(pitch) / np.sqrt(2), -np.sin(pitch)])
rt = np.cross(fw, [0, 0, 1.0]); rt /= np.linalg.norm(rt); up = np.cross(rt, fw)
def proj(p):
    d = np.asarray(p, float) - cam
    z = d @ fw
    return W / 2 + f * (d @ rt) / z, H * 0.5 - f * (d @ up) / z, z
# horizon row: where points at infinity on the water project
dh = np.array([fw[0], fw[1], 0.0])
hor = H * 0.5 - f * (dh @ up) / (dh @ fw)
# ---- sky and water base
yy = np.arange(H, dtype=np.float32)[:, None]
sky = np.exp(-np.clip(hor - yy, 0, None) / (0.10 * H))
base = np.zeros((H, W, 3), np.float32)
base += (yy < hor)[..., None] * (srgb('#03050d') + sky[..., None] * srgb('#1a1630') * 0.55)
wat = np.clip((yy - hor) / (H - hor), 0, 1)
base += (yy >= hor)[..., None] * (srgb('#020409') * (1 + 0.0 * wat[..., None]) + np.exp(-wat * 9)[..., None] * srgb('#141228') * 0.5)
N.img += base
rng = np.random.default_rng(3)
for _ in range(int(900)):                                   # stars
    x, y = rng.uniform(0, W), rng.uniform(0, hor - 6 * S)
    b = rng.pareto(2.2) * 0.02 + 0.006
    N.dot(x, y, np.array([0.8, 0.85, 1.0]) * min(b, 0.5) * (1 - np.exp(-(hor - y) / (0.05 * H))), 0.7 * S + 0.3, glow=False)
# far shore: low hills silhouette with a few village lights
xs = np.arange(W)
hill = hor - (0.018 + 0.016 * fbm((1, W), np.random.default_rng(5), 4, 3)[0] * 0 ) * H
prof = gaussian_filter(np.random.default_rng(5).normal(size=W * 2), 60 * S)[:W]; prof = prof / np.abs(prof).max()
prof2 = gaussian_filter(np.random.default_rng(6).normal(size=W * 2), 14 * S)[:W]; prof2 = prof2 / np.abs(prof2).max()
hill = hor - (0.020 + 0.016 * prof + 0.004 * prof2) * H
mask = ((yy > hill[None, :]) & (yy <= hor + 1)).astype(np.float32)
N.over(np.broadcast_to(srgb('#010204'), (H, W, 3)).copy(), mask)
for _ in range(140):
    x = rng.uniform(0, W); y = hor - rng.uniform(0.0, 0.006) * H - 1
    N.dot(x, y, np.array([1.0, 0.7, 0.35]) * rng.uniform(0.05, 0.3), 0.8 * S + 0.2)
# ---- lanterns
def colour(n, t):
    r = sum(t.values())
    s = str(n)
    if s == s[::-1]: return srgb('#e9f4ff') * 1.25, r                       # a palindrome itself
    if '4,4' in t: return srgb('#39e0c8') * 1.15, r                         # two of full length
    if '4,3' not in t and '3,3' not in t: return srgb('#b05cff') * 1.2, r   # needs a 1- or 2-digit partner
    ramp = [srgb('#ff2a1a'), srgb('#ff5a14'), srgb('#ff8a12'), srgb('#ffb21c'), srgb('#ffd23c'), srgb('#ffe678')]
    k = min(r, 12)
    idx = np.interp(k, [1, 2, 3, 5, 8, 12], range(6))
    i = int(np.floor(idx)); fr = idx - i
    c = ramp[i] * (1 - fr) + ramp[min(i + 1, 5)] * fr
    return c, r
def rev2(a): return (a % 10) * 10 + a // 10
items = []
jit = np.random.default_rng(11)
for n in range(1000, 10000):
    X, Y = n // 100, rev2(n % 100)
    dx, dy = jit.normal(0, 0.11, 2)
    px, py, z = proj([X + dx, Y + dy, 0.27])
    qx, qy, _ = proj([X + dx, Y + dy, -0.27])       # mirror point in the water
    items.append((z, px, py, qy, n))
items.sort(reverse=True)
refl = np.zeros((H, W, 3), np.float32)
R0 = 0.27
for z, px, py, qy, n in items:
    t = info[str(n)]
    r_px = f * R0 / z
    if not t:
        N.lantern(px, py, r_px, srgb('#5a6680'), 'round', lit=False)
        continue
    c, r = colour(n, t)
    # reflection streak
    sy = max(1.0, r_px * 2.6); sx = max(0.8, r_px * 0.8)
    Rr = int(sy * 3) + 2; Rx = int(sx * 3) + 2
    xi, yi = int(round(px)), int(round(qy + sy * 0.9))
    y0, y1, x0, x1 = max(yi - Rr, 0), min(yi + Rr + 1, H), max(xi - Rx, 0), min(xi + Rx + 1, W)
    if y0 < y1 and x0 < x1:
        gy = np.exp(-((np.arange(y0, y1) - yi) ** 2) / (2 * sy * sy))[:, None]
        gx = np.exp(-((np.arange(x0, x1) - px) ** 2) / (2 * sx * sx))[None, :]
        refl[y0:y1, x0:x1] += (gy * gx)[..., None].astype(np.float32) * c * 0.30 * min(1.0, (r_px / 1.2) ** 2 if r_px < 1.2 else 1.0)
    N.lantern(px, py, r_px, c, 'round', bright=1.0)
# ripple the reflections
nz = fbm((H, W), np.random.default_rng(2), 5, 24)
persp = np.clip((yy - hor) / (H - hor), 0.02, 1)
row = np.arange(H, dtype=np.float32)[:, None] + 0 * xs[None, :]
colx = xs[None, :].astype(np.float32) + (np.sin(row / (2.2 * S * (0.3 + 3 * persp)) + nz * 6) * 2.4 * S * (0.4 + 2.2 * persp))
refl2 = np.stack([map_coordinates(refl[..., c], [row, colx], order=1, mode='nearest') for c in range(3)], -1)
# reflections go UNDER the lanterns: composite by adding where no opaque body -> approximate by adding before bloom, bodies are far brighter
N.img += refl2 * (yy > hor)[..., None]
N.glow += refl2 * 0.25 * (yy > hor)[..., None]
# ---- foreground: a jetty, someone setting one more lantern down
jm = Image.new('L', (W, H), 0); d = ImageDraw.Draw(jm)
d.polygon([(0, 0.885 * H), (0.27 * W, 0.935 * H), (0.27 * W, 0.952 * H), (0.25 * W, H), (0, H)], fill=255)
for px_ in (0.05, 0.155, 0.262):
    d.rectangle([px_ * W - 8 * S, (0.885 + (px_ / 0.27) * 0.05) * H - 30 * S, px_ * W + 8 * S, H], fill=255)
jet = np.asarray(jm, np.float32) / 255
fx, fy, fh = 0.185 * W, 0.922 * H, 0.31 * H
fig, J = figure_mask(W, H, fx, fy, fh, 'crouch')
ch_, J2 = figure_mask(W, H, 0.075 * W, 0.90 * H, 0.15 * H, 'child')
sil = np.clip(jet + fig + ch_, 0, 1)
lx, ly = J['hand'][0] + 22 * S, J['hand'][1] + 48 * S
lc = srgb('#ffd23c')
light = rim_light(fig, lx, ly, lc, 300 * S, S, 3.0) + rim_light(ch_, lx, ly, lc, 700 * S, S, 0.5)
# plank tops catch the lantern
yyf, xxf = np.mgrid[0:H, 0:W].astype(np.float32)
dd = np.sqrt((xxf - lx) ** 2 + ((yyf - ly) * 2.5) ** 2)
plank = jet * (1 - fig) * np.exp(-dd / (220 * S)) * (0.75 + 0.25 * np.sin(xxf * 0.9 / S + yyf * 0.25 / S))
light += plank[..., None] * lc * 0.16
N.over(np.broadcast_to(srgb('#020203'), (H, W, 3)) + light, sil)
N.lantern(lx, ly, 36 * S, lc, 'round', bright=1.0)
N.lantern(J2['hand'][0], J2['hand'][1] - 24 * S, 14 * S, srgb('#ff5a14'), 'round')
N.develop(exposure=1.0, bloom_gain=0.55, bloom_kw=dict(sig=(3 * S + 1, 10 * S, 34 * S, 120 * S), w=(0.45, 0.28, 0.16, 0.12))).save(out)
