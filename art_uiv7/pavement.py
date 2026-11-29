"""THE STONE NOBODY CUT — mosaic.  One stone per street: streets 1..4096 of the Laver table A_24,
in reading order, 64 to a line.  The colour of a stone is the number of steps in that street's flight
(its period, a power of two).  The legend at the foot has a socket for every power of two from 4 to
65536; the sockets for 32, 512, 2048, 8192, ... are bare mortar because no such stone was needed.
usage: pavement.py W out.png"""
import sys, json, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, __file__.rsplit('/', 1)[0] + '/math_laver' if '/' in __file__ else 'math_laver')
import laver
W = int(sys.argv[1]); OUT = sys.argv[2]; S = W / 2048.0; NL = 24; G = 64
per, flat, off, pos = laver.periods(NL, 900_000_000); del flat
E_ = np.round(np.log2(per[1:G * G + 1])).astype(int)          # exponent j of street a = 1..4096
cnt = {int(j): int((E_ == j).sum()) for j in sorted(set(E_.tolist()))}
def hexc(s): return np.array([int(s[i:i + 2], 16) for i in (1, 3, 5)], np.float32) / 255
def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r = gaussian_filter(r, sig, mode='wrap'); r -= r.mean(); return r / r.std()
STONE = {2: '#ece2c8', 3: '#d9a79a', 4: '#27326e', 6: '#6f7aa8', 7: '#8a6f9c', 8: '#e3b34f', 10: '#3f7d6e', 11: '#a8672f', 12: '#b9552f', 14: '#5a3b6b', 15: '#777777', 16: '#12142a'}
STONE = {k: hexc(v) for k, v in STONE.items()}
RED = hexc('#d8362b'); GROUT = hexc('#4a4038'); MARB = hexc('#e9e2d2')
rng = np.random.default_rng(24)
img = MARB[None, None] * (1 + 0.02 * noise((W, W), 1.0 * S, 1)[..., None] + 0.03 * noise((W, W), 70 * S, 2)[..., None])
vein = np.abs(noise((W, W), 38 * S, 3) + 0.4 * noise((W, W), 9 * S, 4)); img *= (1 - 0.10 * np.exp(-vein / 0.035))[..., None]

def lay(ax0, ay0, cell, cols, rows, colours, present, seed):
    """a bed of grout with cols x rows stones; colours (rows,cols,3); present mask"""
    r = np.random.default_rng(seed)
    w = cols * cell; h = rows * cell; m = int(0.35 * cell)
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float32)
    ci = np.minimum((xx / cell).astype(int), cols - 1); ri = np.minimum((yy / cell).astype(int), rows - 1)
    jx = r.normal(0, 0.035, (rows, cols)); jy = r.normal(0, 0.035, (rows, cols)); th = r.normal(0, 0.05, (rows, cols))
    hw = 0.41 + r.normal(0, 0.018, (rows, cols)); hh = 0.41 + r.normal(0, 0.018, (rows, cols))
    u = xx / cell - ci - 0.5 - jx[ri, ci]; v = yy / cell - ri - 0.5 - jy[ri, ci]
    c, s = np.cos(th[ri, ci]), np.sin(th[ri, ci]); u, v = c * u + s * v, -s * u + c * v
    rad = 0.07
    qx = np.abs(u) - hw[ri, ci] + rad; qy = np.abs(v) - hh[ri, ci] + rad
    sd = np.hypot(np.maximum(qx, 0), np.maximum(qy, 0)) + np.minimum(np.maximum(qx, qy), 0) - rad      # <0 inside
    sd = sd + 0.012 * noise((h, w), 2.0 * S, seed + 1)
    mask = np.clip(-sd * cell / 1.2 + 0.5, 0, 1) * present[ri, ci]
    tone = 1 + r.normal(0, 0.055, (rows, cols, 1)); tint = 1 + r.normal(0, 0.02, (rows, cols, 3))
    col = (colours * tone * tint)[ri, ci]
    bev = np.clip(1 + sd / 0.10, 0, 1)                         # 0 in the middle, 1 at the edge
    lightdir = (-u - v) / np.maximum(np.hypot(u, v), 1e-3) * 0.7
    col = col * (1 + 0.16 * bev * lightdir)[..., None] * (1 + 0.05 * noise((h, w), 0.8 * S, seed + 2) + 0.05 * noise((h, w), 5 * S, seed + 3))[..., None]
    glint = (r.random((rows, cols)) < 0.10)[ri, ci] * np.exp(-((u + 0.12) ** 2 + (v + 0.14) ** 2) / 0.02)
    isgold = (np.abs(colours - STONE[8]).sum(-1) < 1e-3)[ri, ci]
    col = col + (0.35 * glint * isgold)[..., None]
    gr = GROUT[None, None] * (1 + 0.10 * noise((h, w), 1.2 * S, seed + 4)[..., None]) * (1 - 0.25 * gaussian_filter(mask, 0.12 * cell))[..., None]
    bed = gr * (1 - mask[..., None]) + col * mask[..., None]
    # bed edge
    sl = (slice(ay0, ay0 + h), slice(ax0, ax0 + w)); img[sl] = bed
    img[ay0 - m:ay0, ax0 - m:ax0 + w + m] = GROUT * 0.9; img[ay0 + h:ay0 + h + m, ax0 - m:ax0 + w + m] = GROUT * 0.9
    img[ay0 - m:ay0 + h + m, ax0 - m:ax0] = GROUT * 0.9; img[ay0 - m:ay0 + h + m, ax0 + w:ax0 + w + m] = GROUT * 0.9

cell = int(25 * S); gw = G * cell; ax0 = (W - gw) // 2; ay0 = int(120 * S)
cols = np.array([STONE[j] for j in E_]).reshape(G, G, 3).copy(); cols[0, 0] = RED
lay(ax0, ay0, cell, G, G, cols, np.ones((G, G), np.float32), 100)
# legend: sockets for j = 2..16
js = list(range(2, 17)); lc = int(44 * S); lx0 = ax0; ly0 = ay0 + gw + int(64 * S)
lcols = np.array([STONE.get(j, GROUT) for j in js]).reshape(1, len(js), 3)
pres = np.array([1.0 if cnt.get(j, 0) > 0 else 0.0 for j in js], np.float32).reshape(1, -1)
gapc = 2                                                    # legend stones spaced out: lay one by one
for i, j in enumerate(js):
    lay(lx0 + i * int(lc * 2.42), ly0, lc, 1, 1, lcols[:, i:i + 1], pres[:, i:i + 1], 200 + i)
im = Image.fromarray((np.clip(img, 0, 1) * 255 + .5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz * S))
pc = (84, 76, 70); rc = (190, 48, 38)
dr.text((W // 2, int(62 * S)), 'T H E   S T O N E   N O B O D Y   C U T', font=F('Regular', 40), fill=pc, anchor='mm')
for i, j in enumerate(js):
    cx = lx0 + i * int(lc * 2.42) + lc // 2
    dr.text((cx, ly0 + lc + int(22 * S)), f'{2 ** j}', font=F('Regular', 19), fill=pc, anchor='mm')
    c_ = cnt.get(j, 0)
    dr.text((cx, ly0 + lc + int(46 * S)), f'{c_}' if c_ else 'none', font=F('Italic', 18), fill=pc if c_ else rc, anchor='mm')
by = ly0 + lc + int(84 * S)
L = ['One stone for each of the first 4096 streets, sixty-four to a line; its colour is the number of steps in that street\'s flight.',
     'Below, a socket for every number of steps a street could have. Five of them were never filled: 32, 512, 2048, 8192, 16384.',
     'The red stone is the first street. It has sixteen steps, and it is waiting for thirty-two.']
for i, l in enumerate(L): dr.text((ax0 - int(8 * S), by + int(31 * i * S)), l, font=F('Italic', 24.5), fill=pc)
dr.text((ax0 - int(8 * S), by + int(104 * S)), f'Laver table A{NL} (16,777,216 streets); streets a = 1 … 4096; steps per flight = period of row a.  2048 and 16384 turn up further along (streets 4352 and 20480); 32, 512 and 8192 do not, anywhere in the first 65,535 streets.',
        font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(13.2 * S)), fill=pc)
im.save(OUT); json.dump(dict(n=NL, counts_by_exponent=cnt), open(OUT.replace('.png', '.json'), 'w')); print('saved', OUT, cnt)
