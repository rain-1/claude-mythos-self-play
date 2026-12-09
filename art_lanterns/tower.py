"""840 Nights — the integers 0..N on a helix (840 to a turn, height = log(1+n/840));
sigma = tau_{18(28),0(40)} . tau_{5(15),4(42)} moves every lantern along its string.
Every cycle has length 1,2,3,4,5,7 or 8, so the whole tower returns after lcm = 840 steps."""
import sys, numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates
from lantern import Night, srgb, fbm, figure_mask, rim_light
sys.path.insert(0, 'math'); from ct import tau, cycle
W = int(sys.argv[1]); out = sys.argv[2]; H = W * 4 // 3; S = W / 3072
TURNS = int(sys.argv[3]) if len(sys.argv) > 3 else 24
TH0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.6
NMAX = 840 * TURNS
t1 = tau(18, 28, 0, 40); t2 = tau(5, 15, 4, 42); sig = lambda n: t2(t1(n))
L = np.ones(NMAX, int); nxt = np.arange(NMAX)
for n in range(NMAX):
    c = cycle(n, sig); L[n] = len(c); nxt[n] = c[1] if len(c) > 1 else n
assert set(np.unique(L)) <= {1, 2, 3, 4, 5, 7, 8}
COL = {2: srgb('#ffb41e'), 3: srgb('#ff3a22'), 4: srgb('#ff4fb4'), 5: srgb('#58e86c'), 7: srgb('#30d4ff'), 8: srgb('#a474ff')}
KZ = 1.62; D = 9.0; ZC = 0.22; f = 4850 * S; yh = 0.79 * H
def pos(n):
    th = 2 * np.pi * n / 840 + TH0
    return np.cos(th), np.sin(th), KZ * np.log1p(n / 840) + 0.12
def proj(X, Y, Z):
    d = Y + D
    return W / 2 + f * X / d, yh - f * (Z - ZC) / d, d
N = Night(W, H, seed=4)
yy = np.arange(H, dtype=np.float32)[:, None]
sky = np.exp(-np.clip(yh - yy, 0, None) / (0.16 * H))
N.img += (yy < yh)[..., None] * (srgb('#02040b') + sky[..., None] * srgb('#15142c') * 0.5)
rng = np.random.default_rng(8)
for _ in range(1500):
    x, y = rng.uniform(0, W), rng.uniform(0, yh)
    b = min(rng.pareto(2.2) * 0.02 + 0.005, 0.4)
    N.dot(x, y, np.array([0.8, 0.85, 1.0]) * b * (1 - np.exp(-(yh - y) / (0.06 * H))), 0.6 * S + 0.3, glow=False)
prof = gaussian_filter(rng.normal(size=W * 2), 70 * S)[:W]; prof /= np.abs(prof).max()
hill = yh - (0.012 + 0.009 * prof) * H
N.over(np.broadcast_to(srgb('#010204'), (H, W, 3)).copy(), ((yy > hill[None, :]) & (yy <= yh)).astype(np.float32))
for _ in range(90):
    N.dot(rng.uniform(0, W), yh - rng.uniform(1, 0.004 * H), np.array([1.0, 0.7, 0.35]) * rng.uniform(0.04, 0.2), 0.7 * S + 0.2)
# ---- strings (additive threads), one layer per cycle length, 2x supersampled
P = np.array([proj(*pos(n)) for n in range(NMAX)])
strings = np.zeros((H, W, 3), np.float32)
for Lc, col in COL.items():
    im = Image.new('L', (2 * W, 2 * H), 0); d = ImageDraw.Draw(im)
    for n in np.nonzero(L == Lc)[0]:
        m = nxt[n]
        if m < NMAX:
            d.line([(2 * P[n, 0], 2 * P[n, 1]), (2 * P[m, 0], 2 * P[m, 1])], fill=255, width=max(1, int(round(2.0 * S))))
    a = np.asarray(im.resize((W, H), Image.LANCZOS), np.float32) / 255
    strings += a[..., None] * col * (0.17 if Lc < 5 else 0.30)
N.img += strings; N.glow += strings * 0.6
# ---- lanterns and fixed points, far to near
order = np.argsort(-P[:, 2])
for n in order:
    x, y, d = P[n]
    if L[n] == 1:
        N.dot(x, y, np.array([1.0, 0.8, 0.55]) * 0.16 * (9.0 / d) ** 2, 1.1 * S * 9.0 / d)
    else:
        r = f * 0.0185 * (1 + 0.05 * L[n]) / d
        N.lantern(x, y, r, COL[L[n]], 'tall' if L[n] in (5, 7, 8) else 'round', bright=1.0 if d < D else 0.8)
# ---- water: mirror everything above the waterline
hw = int(round(yh)); hb = H - hw
row = np.arange(hb, dtype=np.float32)[:, None] + np.zeros((1, W), np.float32)
nz = fbm((hb, W), np.random.default_rng(2), 5, 16)
depth = (row + 2) / hb
src_r = hw - 1 - row * 1.0 - nz * 10 * S * depth
src_c = np.arange(W, dtype=np.float32)[None, :] + np.sin(row / (1.6 * S * (0.4 + 4 * depth)) + nz * 5) * 5 * S * (0.3 + 2 * depth)
for A in (N.img, N.glow):
    top = A[:hw].copy()
    A[hw:] = np.stack([gaussian_filter(map_coordinates(top[..., c], [src_r, src_c], order=1, mode='nearest'), (6 * S, 0.6 * S)) for c in range(3)], -1) * np.array([0.50, 0.52, 0.60], np.float32)
# ---- near shore and watchers
bank = Image.new('L', (W, H), 0); d = ImageDraw.Draw(bank)
xs = np.arange(0, W + 1, 8)
by = H * 0.962 + H * 0.018 * np.sin(xs / W * 5.1 + 1.0) - H * 0.03 * np.exp(-((xs / W - 0.18) / 0.14) ** 2)
d.polygon([(0, H)] + list(zip(xs.tolist(), by.tolist())) + [(W, H)], fill=255)
sil = np.asarray(bank, np.float32) / 255
light = np.zeros((H, W, 3), np.float32)
tw = (W / 2, yh - 0.2 * H)
for fx, fh, pose, flip in ((0.14, 0.085, 'point', False), (0.185, 0.055, 'child', False), (0.235, 0.08, 'stand', False), (0.80, 0.078, 'stand', True)):
    yb = np.interp(fx * W, xs, by) + 6 * S
    m, J = figure_mask(W, H, fx * W, yb, fh * H, pose, flip=flip)
    light += rim_light(m, tw[0], tw[1], srgb('#ff9a50'), 4000 * S, S, 0.22)
    sil = np.clip(sil + m, 0, 1)
N.over(np.broadcast_to(srgb('#010102'), (H, W, 3)) + light, sil)
N.develop(exposure=1.05, bloom_gain=0.6, bloom_kw=dict(sig=(2.5 * S + 1, 9 * S, 30 * S, 110 * S), w=(0.45, 0.28, 0.16, 0.12))).save(out)
