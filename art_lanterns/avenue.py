"""The Odd Side of the Street — lamp a is lit iff a^2+1 is prime.
Odd a on the left (only a = 1 ever lights: 1+1 = 2), even a on the right.
Lantern colour = last digit of a (0 amber, 4 rose, 6 blue-green); 1 and 2 are white."""
import sys, numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates
from lantern import Night, srgb, fbm, figure_mask, rim_light
W = int(sys.argv[1]); out = sys.argv[2]; H = W * 9 // 16; S = W / 4096
isp = np.load('math/a2p1_small.npy'); AMAX = 6000
f = 0.92 * W; yh = 0.60 * H; vx = 0.40 * W
EYE = 0.40; CX = -0.55; SP = 1.0; CZ = -2.5; HALF = 1.0; LZ = 1.0; R0 = 0.14
def proj(X, Z, d):
    return vx + f * (X - CX) / d, yh - f * (Z - EYE) / d
N = Night(W, H, seed=9)
yy = np.arange(H, dtype=np.float32)[:, None]; xx = np.arange(W, dtype=np.float32)[None, :]
sky = np.exp(-np.clip(yh - yy, 0, None) / (0.13 * H))
N.img += (yy < yh)[..., None] * (srgb('#02040a') + sky[..., None] * srgb('#16142a') * 0.5)
N.img += (yy >= yh)[..., None] * srgb('#020306')
rng = np.random.default_rng(12)
for _ in range(1600):
    x, y = rng.uniform(0, W), rng.uniform(0, yh)
    b = min(rng.pareto(2.2) * 0.02 + 0.005, 0.4)
    N.dot(x, y, np.array([0.8, 0.85, 1.0]) * b * (1 - np.exp(-(yh - y) / (0.05 * H))), 0.6 * S + 0.3, glow=False)
# milky band
band = fbm((H, W), np.random.default_rng(1), 5, 3)
bx = (xx - 0.72 * W) * 0.8 + (yy - 0.2 * H) * 0.6
N.img += ((yy < yh) * np.exp(-(bx / (0.13 * W)) ** 2) * (0.6 + 0.4 * band) * sky.clip(0, 1) ** 0 * (1 - sky))[..., None] * srgb('#20264a') * 0.7
# low dark land at the horizon
prof = gaussian_filter(rng.normal(size=W * 2), 90 * S)[:W]; prof /= np.abs(prof).max()
N.over(np.broadcast_to(srgb('#010203'), (H, W, 3)).copy(), ((yy > yh - (0.006 + 0.004 * prof[None, :]) * H) & (yy <= yh)).astype(np.float32))
COLS = {0: srgb('#ffb21c'), 4: srgb('#ff3f6a'), 6: srgb('#2fe0c0')}
WHITE = srgb('#f2f6ff') * 1.2
refl = np.zeros((H, W, 3), np.float32)
posts = Image.new('L', (2 * W, 2 * H), 0); pd = ImageDraw.Draw(posts)
lamps = []
for a in range(AMAX, 0, -1):
    d = a * SP - CZ; side = -1 if a % 2 else 1
    X = side * HALF
    xg, yg = proj(X, 0.0, d); xl, yl = proj(X - side * 0.22, LZ, d); xt, yt = proj(X, LZ + 0.26, d)
    r = f * R0 / d; fog = np.exp(-d / 2600.0)
    if d < 400:                                    # post: pole, arm, hook
        w = max(1.0, 2 * f * 0.022 / d)
        pd.line([(2 * xg, 2 * yg), (2 * xt, 2 * yt)], fill=255, width=int(round(w * 2)))
        pd.line([(2 * xt, 2 * yt), (2 * xl, 2 * yt)], fill=255, width=max(1, int(round(w * 1.3))))
        pd.line([(2 * xl, 2 * yt), (2 * xl, 2 * (yl - r * 1.0))], fill=255, width=max(1, int(round(w * 0.6))))
    lit = bool(isp[a])
    col = WHITE if a <= 2 else COLS.get(a % 10, srgb('#888888'))
    lamps.append((a, xl, yl, r, lit, col, fog, d))
pm = np.asarray(posts.resize((W, H), Image.LANCZOS), np.float32) / 255
N.over(np.broadcast_to(srgb('#010102'), (H, W, 3)).copy(), pm)
for a, xl, yl, r, lit, col, fog, d in lamps:
    if not lit:
        if r > 1.5: N.lantern(xl, yl, r, srgb('#56607a'), 'round', lit=False)
        continue
    N.lantern(xl, yl, r, col * fog, 'round')
    # reflection in the wet road: mirror about the ground plane
    yr = 2 * yh - yl + 2 * f * EYE / d * 0  # image of the lamp under the ground: y = yh + f*(LZ+EYE)/d
    yr = yh + f * (LZ + EYE) / d
    sy = max(1.2, r * 3.2); sx = max(0.8, r * 0.75)
    Ry, Rx = int(sy * 3) + 2, int(sx * 3) + 2
    xi, yi = int(round(xl)), int(round(yr))
    y0, y1, x0, x1 = max(yi - Ry, int(yh) + 1), min(yi + Ry + 1, H), max(xi - Rx, 0), min(xi + Rx + 1, W)
    if y0 < y1 and x0 < x1:
        gy = np.exp(-((np.arange(y0, y1) - yr) ** 2) / (2 * sy * sy))[:, None]
        gx = np.exp(-((np.arange(x0, x1) - xl) ** 2) / (2 * sx * sx))[None, :]
        refl[y0:y1, x0:x1] += (gy * gx)[..., None].astype(np.float32) * col * fog * 0.5 * min(1.0, (r / 1.2) ** 2)
# wet cobbles: break the reflections up, add pooled light on the road under each near lamp
hb = H - int(yh)
rowi = np.arange(H, dtype=np.float32)[:, None] + np.zeros((1, W), np.float32)
depth = np.clip((rowi - yh) / (H - yh), 0.003, 1)
nz = fbm((H, W), np.random.default_rng(2), 5, 20)
colx = xx + np.sin(rowi / (1.5 * S * (0.3 + 5 * depth)) + nz * 5) * 4 * S * (0.2 + 2.5 * depth)
refl = np.stack([map_coordinates(refl[..., c], [rowi, colx], order=1, mode='nearest') for c in range(3)], -1)
# cobble pattern in road coordinates (u across, v along)
dd = f * EYE / np.maximum(rowi - yh, 0.5); uu = (xx - vx) * dd / f + CX
cob = 0.78 + 0.22 * (np.sin(uu * 28) * np.sin(dd * 28 + 1.3 * np.sin(uu * 9)) > -0.55)
road = (np.abs(uu) < HALF * 0.86).astype(np.float32)
road = gaussian_filter(road, 1.5 * S)
N.img += refl * (rowi > yh)[..., None] * (0.25 + 0.75 * road * cob)[..., None]
N.glow += refl * 0.2 * (rowi > yh)[..., None]
# ---- the lamplighter, on the odd side, at lamp 3 (3*3+1 = 10)
a = 3; d = a * SP - CZ
xg, yg = proj(-HALF + 0.42, 0.0, d); ph = f * 0.62 / d
m, J = figure_mask(W, H, xg, yg, ph, 'reach', flip=True)
im = Image.fromarray((m * 255).astype(np.uint8)); dr = ImageDraw.Draw(im)
xl3, yl3 = proj(-HALF + 0.22, LZ, d); r3 = f * R0 / d
dr.line([J['hand'], (xl3 + r3 * 0.2, yl3 + r3 * 1.3)], fill=255, width=max(2, int(5 * S)))
dr.line([(J['hand'][0] + 0.03 * ph, J['hand'][1] + 0.28 * ph), J['hand']], fill=255, width=max(2, int(5 * S)))
m = np.asarray(im, np.float32) / 255
l2 = proj(HALF - 0.22, LZ, 2 * SP - CZ); l1 = proj(-HALF + 0.22, LZ, 1 * SP - CZ)
light = rim_light(m, l2[0], l2[1], WHITE, 2500 * S, S, 0.9) + rim_light(m, l1[0], l1[1], WHITE, 1500 * S, S, 0.5)
N.over(np.broadcast_to(srgb('#010102'), (H, W, 3)) + light, m)
tip = (xl3 + r3 * 0.2, yl3 + r3 * 1.3)
N.dot(tip[0], tip[1], np.array([1.0, 0.6, 0.2]) * 2.5, 3.2 * S)          # the taper's flame
N.develop(exposure=1.05, bloom_gain=0.62, bloom_kw=dict(sig=(3 * S + 1, 10 * S, 34 * S, 120 * S), w=(0.45, 0.28, 0.16, 0.12))).save(out)
