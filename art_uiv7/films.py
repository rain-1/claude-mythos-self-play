"""EIGHT FILMS — sun print (cyanotype).  The Laver table A_8 made by eight exposures.
Film k is black where binary digit k of (a*b - 1) is 1, and lies on the paper for 2^k seconds.
Doses add, so the blue left on the big sheet is exactly how far each landing lies below the roof.
usage: films.py W out.png"""
import sys, json, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, __file__.rsplit('/', 1)[0] + '/math_laver' if '/' in __file__ else 'math_laver')
import laver
W = int(sys.argv[1]); OUT = sys.argv[2]; S = W / 2048.0; n = 8; N = 1 << n
T = laver.full(n); V = T - 1
def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r = gaussian_filter(r, sig, mode='wrap'); r -= r.mean(); return r / r.std()
paper = np.array([0.957, 0.937, 0.878]); img = np.ones((W, W, 3)) * paper
img *= (1 + 0.016 * noise((W, W), 0.9 * S, 1)[..., None] + 0.012 * noise((W, W), 50 * S, 2)[..., None])
blue_lo = np.array([0.40, 0.60, 0.77]); blue_hi = np.array([0.030, 0.105, 0.275])
def sunprint(dose, px0, py0, k, pad):
    """dose in [0,1] on a PWxPW array -> brushed coat at (px0,py0) (top-left of the image area)"""
    PW = dose.shape[0]; Q = PW + 2 * pad
    expo = 1.0 + 0.05 * noise((Q, Q), 120 * S, 10 + k) + 0.03 * noise((Q, Q), 12 * S, 20 + k)
    full = np.ones((Q, Q), np.float32); full[pad:pad + PW, pad:pad + PW] = dose
    full = gaussian_filter(full, 0.45 * S)                               # contact is never perfect
    b = np.clip(expo * full, 0, 1) ** 0.80
    y2, x2 = np.mgrid[0:Q, 0:Q].astype(np.float32)
    b = np.clip(b * (1 + 0.035 * noise((Q, Q), (1.2 * S, 60 * S), 30 + k)), 0, 1)
    tb = pad * 0.45 * (1 + 0.8 * noise((Q,), 9 * S, 40 + k)); tb2 = pad * 0.45 * (1 + 0.8 * noise((Q,), 9 * S, 50 + k))
    coat = np.clip((x2 - tb[:, None] * 0.6 - 3 * S) / (2.5 * S), 0, 1) * np.clip((Q - tb2[:, None] * 0.6 - 3 * S - x2) / (2.5 * S), 0, 1)
    coat *= np.clip((y2 - 4 * S - 0.25 * tb[None, :]) / (2.5 * S), 0, 1) * np.clip((Q - 4 * S - 0.25 * tb2[None, :] - y2) / (2.5 * S), 0, 1)
    col = blue_lo[None, None, :] * (1 - b[..., None]) + blue_hi[None, None, :] * b[..., None]
    t = np.clip(b * 2.4, 0, 1)[..., None]; unexp = paper * np.array([0.975, 0.985, 0.99])
    col = unexp * (1 - t) + col * t
    col *= (1 + 0.03 * noise((Q, Q), 0.8 * S, 70 + k)[..., None])
    sl = (slice(py0 - pad, py0 - pad + Q), slice(px0 - pad, px0 - pad + Q)); a_ = coat[..., None]
    img[sl] = img[sl] * (1 - a_) + col * a_
up = lambda A, f: np.kron(A, np.ones((f, f), np.float32))
pad = int(22 * S); pf = int(14 * S); big = int(5 * S) * N; sm = int(S) * N
gapx = int(66 * S); gx = int(50 * S)
ox = (W - (big + gapx + 2 * sm + gx)) // 2 + int(4 * S); oy = int(236 * S)
depth = 1 - V / (N - 1.0)                                  # the summed dose: 0 on the roof, 1 at the water
sunprint(up(depth.astype(np.float32), int(5 * S)), ox, oy, 0, pad)
pos = {}
gy = (big - 4 * sm) // 3
for k in range(n):
    film = ((V >> (n - 1 - k)) & 1) == 0                   # clear where the digit is 0 -> light passes
    c, r = k % 2, k // 2
    fx = ox + big + gapx + c * (sm + gx); fy = oy + r * (sm + gy)
    sunprint(up(film.astype(np.float32) * (0.50 + 0.5 * (1 - k / (n - 1)) ** 0.7), int(S)), fx, fy, 100 + 10 * k, pf)
    pos[k] = (fx, fy)
im = Image.fromarray((np.clip(img, 0, 1) * 255 + .5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz * S))
pc = (78, 78, 90); rc = (205, 52, 42)
for k in range(n):
    fx, fy = pos[k]; secs = 1 << (n - 1 - k)
    dr.text((fx - pf + int(4 * S), fy + sm + pf + int(3 * S)), f'film {k + 1}', font=F('Italic', 21), fill=pc)
    dr.text((fx + sm + pf - int(4 * S), fy + sm + pf + int(5 * S)), f'{secs} s', font=F('Regular', 19), fill=pc, anchor='ra')
dr.text((ox - pad + int(4 * S), oy + big + pad + int(4 * S)), 'all eight, one after another on the same sheet: 255 s', font=F('Italic', 24), fill=pc)
# the one red: the first street
dr.line([(ox - pad - int(20 * S), oy + int(2 * S)), (ox - pad - int(4 * S), oy + int(2 * S))], fill=rc, width=max(int(3 * S), 1))
dr.text((ox - pad + int(2 * S), oy - pad - int(6 * S)), 'street 1 runs along the top edge', font=F('Italic', 19), fill=rc, anchor='lb')
dr.text((ox - pad, int(112 * S)), 'Eight Films', font=F('Regular', 54), fill=pc)
by = oy + big + pad + int(62 * S)
per = np.array([int(np.argmax(T[a] == N)) + 1 for a in range(N)])
L = ['A town of 256 streets, seen from straight above. Nobody drew it: eight black-and-clear films were laid on the paper in turn,',
     'the first for 128 seconds, each next one for half as long. Where every film was clear the paper went full blue: that is the water.',
     'Where every film was black it stayed white: that is the roof. Film 8 alone is a row of stripes; the town is only in the sum.']
for i, l in enumerate(L): dr.text((ox - pad, by + int(34 * i * S)), l, font=F('Italic', 26), fill=pc)
h = {int(p): int((per == p).sum()) for p in sorted(set(per.tolist()))}
dr.text((ox - pad, by + int(116 * S)), f'Laver table A8, one cell = 5×5 pixels (films: 1 pixel). Film k is black where binary digit k of a∗b − 1 is 1; dose = 1 − (a∗b − 1)/255. '
        f'Streets by steps per flight: ' + ', '.join(f'{v}×{k}' for k, v in h.items()) + '.',
        font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(15.4 * S)), fill=pc)
im.save(OUT); json.dump(dict(n=n, streets_by_period=h), open(OUT.replace('.png', '.json'), 'w')); print('saved', OUT, h)
