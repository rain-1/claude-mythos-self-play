"""The tower series: the integers 0..N on a log helix (PER to a turn), a map n -> f(n) as strings.
  python3 towers.py W out.png {840|odd|collatz}
840     : sigma = tau_{18(28),0(40)} . tau_{5(15),4(42)}, cycles 1,2,3,4,5,7,8, order 840
odd     : sigma = tau_{0(2),1(4)} . tau_{0(2),1(6)}: every orbit below 200,000 is a cycle of odd length and
          every odd length up to 35 occurs (observed, not proved)
collatz : T(n) = n/2 or (3n+1)/2; colour = number of odd steps before reaching 1"""
import sys, numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter, map_coordinates
from lantern import Night, srgb, fbm, figure_mask, rim_light
sys.path.insert(0, 'math'); from ct import tau, cycle

def ramp(stops, t):
    t = np.clip(t, 0, 1) * (len(stops) - 1); i = int(min(np.floor(t), len(stops) - 2)); fr = t - i
    return stops[i] * (1 - fr) + stops[i + 1] * fr

def spec(mode):
    if mode == '840':
        PER, TURNS = 840, 24; N = PER * TURNS
        t1 = tau(18, 28, 0, 40); t2 = tau(5, 15, 4, 42); f = lambda n: t2(t1(n))
        COL = {2: srgb('#ffb41e'), 3: srgb('#ff3a22'), 4: srgb('#ff4fb4'), 5: srgb('#58e86c'), 7: srgb('#30d4ff'), 8: srgb('#a474ff')}
        cls = np.zeros(N, int); nxt = np.arange(N)
        for n in range(N):
            c = cycle(n, f); cls[n] = len(c) if len(c) > 1 else 0; nxt[n] = c[1] if len(c) > 1 else n
        col = lambda k: COL[k]; tall = lambda k: k in (5, 7, 8)
        return dict(PER=PER, N=N, cls=cls, nxt=nxt, col=col, tall=tall, r0=0.0185, sgain=lambda k: 0.17 if k < 5 else 0.30, th0=0.6, n0=0)
    if mode == 'odd':
        PER, TURNS = 240, 24; N = PER * TURNS
        t1 = tau(0, 2, 1, 4); t2 = tau(0, 2, 1, 6); f = lambda n: t2(t1(n))
        cls = np.zeros(N, int); nxt = np.arange(N)
        for n in range(N):
            c = cycle(n, f, cap=100000); assert f(c[-1]) == n
            cls[n] = len(c) if len(c) > 1 else 0; nxt[n] = c[1] if len(c) > 1 else n
        print('cycle lengths:', sorted(set(cls.tolist())))
        stops = [srgb('#ffb41e'), srgb('#ff3a22'), srgb('#ff4fb4'), srgb('#a474ff'), srgb('#30a8ff'), srgb('#30e0d0'), srgb('#7cf07c'), srgb('#f4f8ff')]
        col = lambda k: ramp(stops, ((k - 3) / 2) / 7.0)          # 3,5,7,...,17+ -> eight hues
        return dict(PER=PER, N=N, cls=cls, nxt=nxt, col=col, tall=lambda k: k >= 11, r0=0.021, sgain=lambda k: 0.07 + 0.02 * min(k, 15), th0=0.6, n0=0)
    if mode == 'collatz':
        PER, TURNS = 96, 26; N = PER * TURNS
        T = lambda n: n // 2 if n % 2 == 0 else (3 * n + 1) // 2
        cls = np.zeros(N, int); nxt = np.arange(N)
        for n in range(1, N):
            x = n; odd = 0
            while x != 1:
                odd += x & 1; x = T(x)
            cls[n] = odd + 1; nxt[n] = T(n) if n > 1 else 1
        cls[0] = -1                                              # 0 is not on the tower
        print('max odd steps:', cls.max() - 1)
        stops = [srgb('#f4f8ff'), srgb('#ffd23c'), srgb('#ffb41e'), srgb('#ff6a1e'), srgb('#ff3a22'), srgb('#ff4fb4'), srgb('#a474ff'), srgb('#30a8ff'), srgb('#30e0d0')]
        col = lambda k: ramp(stops, min((k - 1) / 44.0, 1.0) ** 0.75)
        return dict(PER=PER, N=N, cls=cls, nxt=nxt, col=col, tall=lambda k: k == 1, r0=0.034, sgain=lambda k: 0.5, th0=0.6, n0=1)

def build(W, out, mode):
    sp = spec(mode); PER, NMAX, cls, nxt = sp['PER'], sp['N'], sp['cls'], sp['nxt']
    H = W * 4 // 3; S = W / 3072
    KZ = 1.62 * np.log1p(24) / np.log1p(NMAX / PER); D = 9.0; ZC = 0.22; f = 4850 * S; yh = 0.79 * H
    def pos(n):
        th = 2 * np.pi * n / PER + sp['th0']
        return np.cos(th), np.sin(th), KZ * np.log1p(n / PER) + 0.12
    def proj(X, Y, Z):
        d = Y + D
        return W / 2 + f * X / d, yh - f * (Z - ZC) / d, d
    N = Night(W, H, seed=4)
    yy = np.arange(H, dtype=np.float32)[:, None]
    sky = np.exp(-np.clip(yh - yy, 0, None) / (0.16 * H))
    N.img += (yy < yh)[..., None] * (srgb('#02040b') + sky[..., None] * srgb('#15142c') * 0.5)
    rng = np.random.default_rng({'840': 8, 'odd': 21, 'collatz': 33}[mode])
    for _ in range(1500):
        x, y = rng.uniform(0, W), rng.uniform(0, yh)
        b = min(rng.pareto(2.2) * 0.02 + 0.005, 0.4)
        N.dot(x, y, np.array([0.8, 0.85, 1.0]) * b * (1 - np.exp(-(yh - y) / (0.06 * H))), 0.6 * S + 0.3, glow=False)
    prof = gaussian_filter(rng.normal(size=W * 2), 70 * S)[:W]; prof /= np.abs(prof).max()
    hill = yh - (0.012 + 0.009 * prof) * H
    N.over(np.broadcast_to(srgb('#010204'), (H, W, 3)).copy(), ((yy > hill[None, :]) & (yy <= yh)).astype(np.float32))
    for _ in range(90):
        N.dot(rng.uniform(0, W), yh - rng.uniform(1, 0.004 * H), np.array([1.0, 0.7, 0.35]) * rng.uniform(0.04, 0.2), 0.7 * S + 0.2)
    P = np.array([proj(*pos(n)) for n in range(NMAX)])
    # strings, grouped into at most 10 colour layers
    keys = sorted(set(cls[cls > 0].tolist()))
    groups = {}
    for k in keys: groups.setdefault(min(k, 60) if mode != 'collatz' else (k // 5) * 5 + 1, []).append(k)
    strings = np.zeros((H, W, 3), np.float32)
    for g, ks in groups.items():
        im = Image.new('L', (2 * W, 2 * H), 0); d = ImageDraw.Draw(im)
        for n in np.nonzero(np.isin(cls, ks))[0]:
            m = nxt[n]
            if m < NMAX and m != n:
                d.line([(2 * P[n, 0], 2 * P[n, 1]), (2 * P[m, 0], 2 * P[m, 1])], fill=255, width=max(1, int(round(2.0 * S))))
        a = np.asarray(im.resize((W, H), Image.LANCZOS), np.float32) / 255
        strings += a[..., None] * sp['col'](g) * sp['sgain'](g)
    N.img += strings; N.glow += strings * 0.6
    for n in np.argsort(-P[:, 2]):
        x, y, d = P[n]; k = cls[n]
        if k < 0: continue
        if k == 0:
            N.dot(x, y, np.array([1.0, 0.8, 0.55]) * 0.16 * (9.0 / d) ** 2, 1.1 * S * 9.0 / d)
        else:
            big = 1.9 if (mode == 'collatz' and n == 1) else 1.0
            r = f * sp['r0'] * big * (1 + (0.05 * k if mode == '840' else 0.0)) / d
            N.lantern(x, y, r, sp['col'](k), 'tall' if sp['tall'](k) else 'round', bright=1.0 if d < D else 0.8)
    hw = int(round(yh)); hb = H - hw
    row = np.arange(hb, dtype=np.float32)[:, None] + np.zeros((1, W), np.float32)
    nz = fbm((hb, W), np.random.default_rng(2), 5, 16)
    depth = (row + 2) / hb
    src_r = hw - 1 - row * 1.0 - nz * 10 * S * depth
    src_c = np.arange(W, dtype=np.float32)[None, :] + np.sin(row / (1.6 * S * (0.4 + 4 * depth)) + nz * 5) * 5 * S * (0.3 + 2 * depth)
    for A in (N.img, N.glow):
        top = A[:hw].copy()
        A[hw:] = np.stack([gaussian_filter(map_coordinates(top[..., c], [src_r, src_c], order=1, mode='nearest'), (6 * S, 0.6 * S)) for c in range(3)], -1) * np.array([0.50, 0.52, 0.60], np.float32)
    bank = Image.new('L', (W, H), 0); d = ImageDraw.Draw(bank)
    xs = np.arange(0, W + 1, 8)
    ph, hump = {'840': (1.0, 0.18), 'odd': (2.6, 0.80), 'collatz': (4.0, 0.5)}[mode]
    by = H * 0.962 + H * 0.018 * np.sin(xs / W * 5.1 + ph) - H * 0.03 * np.exp(-((xs / W - hump) / 0.14) ** 2)
    d.polygon([(0, H)] + list(zip(xs.tolist(), by.tolist())) + [(W, H)], fill=255)
    sil = np.asarray(bank, np.float32) / 255
    light = np.zeros((H, W, 3), np.float32)
    people = {'840': ((0.14, 0.085, 'point', False), (0.185, 0.055, 'child', False), (0.235, 0.08, 'stand', False), (0.80, 0.078, 'stand', True)),
              'odd': ((0.84, 0.085, 'point', True), (0.78, 0.08, 'stand', True), (0.12, 0.08, 'stand', False)),
              'collatz': ((0.47, 0.082, 'stand', False), (0.515, 0.056, 'child', True))}[mode]
    for fx, fh, pose, flip in people:
        yb = np.interp(fx * W, xs, by) + 6 * S
        m, J = figure_mask(W, H, fx * W, yb, fh * H, pose, flip=flip)
        light += rim_light(m, W / 2, yh - 0.2 * H, srgb('#ff9a50'), 4000 * S, S, 0.22)
        sil = np.clip(sil + m, 0, 1)
    N.over(np.broadcast_to(srgb('#010102'), (H, W, 3)) + light, sil)
    N.develop(exposure=1.05, bloom_gain=0.6, bloom_kw=dict(sig=(2.5 * S + 1, 9 * S, 30 * S, 110 * S), w=(0.45, 0.28, 0.16, 0.12))).save(out)

if __name__ == '__main__':
    build(int(sys.argv[1]), sys.argv[2], sys.argv[3])
