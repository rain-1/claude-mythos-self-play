"""MORE THAN THE SHORE LOSES -- cut-paper shadow box.   usage: horn.py W out.png
One island in section.  Sheet k has the outline y = 1/h_2k(x)  (h_2k = x^x^...^x, 2k storeys).
All outlines pass through the red hut at (1,1).  Left of it a taller tower gives a HIGHER outline, so the
sheets are stacked low-in-front and the limit (the horn, height e at x = e^-e) stands at the back; right of it
a taller tower gives a LOWER outline, so the limit (the cliff at e^(1/e)) is in front and the earlier, longer
headlands fade behind it.  Paper area is the integral: ridges = what a taller tower gains, headlands = what it loses."""
import sys, math, numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, shift as ndshift
from PIL import Image, ImageDraw, ImageFont
from towers import even_towers, limit_inv, X0, ETA, E
W = int(sys.argv[1]); OUT = sys.argv[2]; S = W/2048.0; f32 = np.float32
KS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64, 128, 512]
def hexc(s): return np.array([int(s[i:i+2], 16) for i in (1, 3, 5)], f32)/255
def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(f32); r = gaussian_filter(r, sig, mode='wrap'); r -= r.mean(); return r/r.std()
# ---------- window and axes ----------
x0w, x1w = int(0.055*W), W-int(0.055*W); y0w, y1w = int(0.050*W), int(0.845*W)
SX = 742*S; SY = 432*S; XL = -0.34; YSEA = y0w + int(1345*S)           # px of x = XL is x0w; sea level row
px = lambda x: x0w + (x-XL)*SX
py = lambda y: YSEA - y*SY
yy, xx = np.mgrid[0:W, 0:W].astype(f32)
# ---------- outlines, 4 sub-columns per pixel ----------
SUB = 4; cols = np.arange(W*SUB); xs = XL + ((cols+0.5)/SUB - x0w)/SX
pos = xs > 1e-9; xc = np.where(pos, xs, 1.0)
T = even_towers(xc, KS); T = {k: np.where(pos, v, 0.0) for k, v in T.items()}
T['inf'] = np.where(pos, limit_inv(xc), 0.0)
ORDER = KS + ['inf']                                                    # near -> far on the left
def sheet_mask(k, side, wob_seed):
    """coverage of the paper under outline k; side 'L' keeps x<1, 'R' keeps x>=1"""
    f = T[k].copy()
    f = f + 0.0016*gaussian_filter1d(np.random.default_rng(wob_seed).standard_normal(len(f)), 3*S*SUB)*6   # scissors wobble (<1 px)
    keep = (xs < 1.0) if side == 'L' else (xs >= 1.0)
    f = np.where(keep & pos, f, -1.0)
    yc = (YSEA - f*SY).astype(f32)                                       # row of the outline per sub-column
    m = np.zeros((W, W), f32)
    for s in range(SUB):
        m += np.clip(yy - yc[s::SUB][None, :] + 0.5, 0, 1)
    return m/SUB
# ---------- palette ----------
INK = dict(sky0=hexc('#2c3a66'), sky1=hexc('#6a6a98'), sky2=hexc('#c58a96'), sky3=hexc('#f0b99a'), sky4=hexc('#f8dfb6'),
           near=hexc('#222b55'), mid=hexc('#4a4f86'), far=hexc('#b9869f'), glow=hexc('#f6c9a2'), tip=hexc('#fdecc8'),
           sea=hexc('#243862'), sea2=hexc('#16224a'), red=hexc('#c8362b'), cream=hexc('#f7ead0'), mat=hexc('#efe6d0'), pencil=hexc('#4b4a55'),
           cloud=hexc('#f3cdb6'), cloud2=hexc('#d9a5a8'))
def ramp(t):
    """depth 0 (near) .. 1 (far)"""
    stops = [(0.0, INK['near']), (0.30, INK['mid']), (0.68, INK['far']), (1.0, INK['glow'])]
    for (a, ca), (b, cb) in zip(stops[:-1], stops[1:]):
        if t <= b: u = (t-a)/(b-a); return ca*(1-u)+cb*u
    return stops[-1][1]
def ramp_r(t):
    stops = [(0.0, INK['near']), (0.25, INK['mid']), (0.6, hexc('#9c86b4')), (1.0, hexc('#c9b2cf'))]
    for (a, ca), (b, cb) in zip(stops[:-1], stops[1:]):
        if t <= b: u = (t-a)/(b-a); return ca*(1-u)+cb*u
    return stops[-1][1]
img = np.zeros((W, W, 3), f32)
def over(col, a):
    global img
    a = a[..., None]; img = img*(1-a) + np.asarray(col, f32)*a
def shadow(a, k=0.35, dx=-4.0, dy=5.0, blur=4.0):
    global img
    sh = gaussian_filter(ndshift(a, (dy*S, dx*S), order=1, mode='constant'), blur*S)
    img *= (1 - k*sh*(1-a))[..., None]
# ---------- sky: torn bands, dawn ----------
bands = [(0.00, 'sky0'), (0.20, 'sky1'), (0.41, 'sky2'), (0.60, 'sky3'), (0.80, 'sky4')]
img[:] = INK['sky0']
Hs = YSEA - y0w
for i, (fr, nm) in enumerate(bands[1:]):
    edge = y0w + fr*Hs + 26*S*gaussian_filter1d(np.random.default_rng(300+i).standard_normal(W), 90*S)*9 + 2.2*S*gaussian_filter1d(np.random.default_rng(320+i).standard_normal(W), 2.5*S)*2
    a = np.clip(yy - edge[None, :] + 0.5, 0, 1)
    shadow(a, 0.10, 0, -3.0, 3.0); over(INK[nm]*(1+0.018*noise((W, W), 1.1*S, 330+i))[..., None], a)
    lip = np.clip(1 - np.abs(yy - edge[None, :] - 1.5*S)/(1.6*S), 0, 1)*a
    over(np.minimum(INK[nm]*1.10, 1), 0.5*lip)
# stars (pinpricks) in the top band, and the moon low on the right
rg = np.random.default_rng(7)
for _ in range(70):
    sx_, sy_ = rg.uniform(x0w, x1w), y0w + rg.uniform(0, 0.19)*Hs*rg.uniform(0.2, 1); r = rg.uniform(0.7, 1.7)*S
    over(INK['cream'], np.clip(1.2 - np.hypot(xx-sx_, yy-sy_)/r, 0, 1)*rg.uniform(0.5, 0.95))
MX, MY, MR = px(1.90), py(1.86), 50*S
dm = np.hypot(xx-MX, yy-MY)
img += (0.16*np.exp(-(dm/(4.2*MR))**2))[..., None]*np.array([1.0, 0.85, 0.6], f32)
am = np.clip(MR - dm + 0.5, 0, 1); shadow(am, 0.16, -3, 4, 4); over(INK['tip']*(1+0.015*noise((W, W), 1.2*S, 41))[..., None], am)
# ---------- clouds: torn strips; one far, one passing between the sheets ----------
def cloud(cx, cy, w, h, seed, col, al=1.0, sh=0.18):
    t = (xx[0]-cx)/w
    env = np.clip(1 - t*t, 0, 1)**0.8
    top = cy - h*env*(0.75+0.5*gaussian_filter1d(np.random.default_rng(seed).standard_normal(W), 28*S)*5.5)
    bot = cy + 0.22*h*env*(1+0.3*gaussian_filter1d(np.random.default_rng(seed+1).standard_normal(W), 40*S)*6)
    a = np.clip(yy - top[None, :] + 0.5, 0, 1)*np.clip(bot[None, :] - yy + 0.5, 0, 1)*(np.abs(t) < 1)[None, :]
    shadow(a*al, sh, -4, 6, 5); over(col*(1+0.02*noise((W, W), 1.2*S, seed+2))[..., None], a*al)
cloud(px(1.50), py(1.42), 430*S, 46*S, 500, INK['cloud'])
cloud(px(0.92), py(2.36), 300*S, 30*S, 510, INK['cloud2'], 0.95)
cloud(px(1.95), py(2.62), 250*S, 24*S, 520, INK['sky2']*1.06, 0.9)
# ---------- the island: 13 depths, far -> near ----------
n = len(ORDER)
for d in range(n-1, -1, -1):                       # d = depth rank (0 nearest)
    t = d/(n-1)
    kL = ORDER[d]; kR = ORDER[n-1-d]
    a = np.maximum(sheet_mask(kL, 'L', 700+d), sheet_mask(kR, 'R', 800+d))
    a *= (yy < YSEA+1)
    col = ramp(t**0.85)
    # alpenglow: paper is warmer the higher it stands; the far sheets catch it most
    hgt = np.clip((YSEA-yy)/SY, 0, 3)
    warm = np.clip((hgt-1.05)/1.6, 0, 1)**1.3*(0.25+0.75*t)
    c = col[None, None, :]*(1-warm[..., None]) + INK['tip'][None, None, :]*warm[..., None]
    cR = ramp_r(t)[None, None, :]*(0.94+0.10*np.clip(hgt/1.0, 0, 1))[..., None]
    c = np.where((xx >= px(1.0))[..., None], cR, c)
    haze = np.clip(1-hgt/0.5, 0, 1)**2*(0.10*t+0.10)                # sea haze at the foot of the far sheets
    c = c*(1-haze[..., None]) + hexc('#8f96c8')[None, None, :]*haze[..., None]
    c = c*(0.90+0.16*np.clip(hgt/1.7, 0, 1))[..., None]
    c = c*(1+0.022*noise((W, W), 1.1*S, 600+d)+0.012*noise((W, W), 30*S, 630+d))[..., None]
    shadow(a, 0.22 if d < n-1 else 0.10, -3.0, 5.0, 6.0)
    inner = np.clip(a - gaussian_filter(ndshift(a, (26*S, -10*S), order=1, mode='nearest'), 22*S), 0, 1)
    c = c*(1+0.34*inner[..., None]*(0.5+0.5*(1-t)))
    over(np.minimum(c, 1), a)
    edge = a*(1-np.clip(ndshift(a, (2.0*S, -1.2*S), order=1), 0, 1))     # lit cut edge (light from the moon side: upper right)
    over(np.minimum(c*1.16+0.03, 1), 0.55*np.clip(ndshift(a, (0, 0), order=0)-ndshift(a, (1.6*S, -1.6*S), order=1), 0, 1))
    if d == 6:                                                # a cloud caught between the ridges
        cloud(px(0.36), py(1.86), 265*S, 30*S, 530, INK['cloud'], 0.97, 0.22)
# ---------- the red hut at (1,1), where every outline passes ----------
hx, hy = px(1.0), py(1.0)
def poly(points, col, al=1.0):
    im = Image.new('L', (W, W), 0); ImageDraw.Draw(im).polygon(points, fill=255)
    a = gaussian_filter(np.asarray(im, f32)/255, 0.6*S); over(col, a*al)
u = 10.5*S
sl = -0.95*SY/SX                                                         # slope of the limit outline at (1,1) in px (dy/dx = -1 in units)
poly([(hx-1.5*u, hy+0.1*u), (hx+1.5*u, hy+0.1*u+3*u*0.0), (hx+1.5*u, hy-1.7*u), (hx-1.5*u, hy-1.7*u)], INK['cream']*0.93)
poly([(hx-1.5*u, hy+0.1*u), (hx+1.5*u, hy+0.1*u), (hx+1.5*u, hy+1.9*u), (hx-1.5*u, hy+0.2*u)], INK['near'])   # footing down to the slope
poly([(hx-2.0*u, hy-1.6*u), (hx, hy-3.3*u), (hx+2.0*u, hy-1.6*u)], INK['red'])
poly([(hx-0.35*u, hy-0.2*u), (hx+0.35*u, hy-0.2*u), (hx+0.35*u, hy-1.1*u), (hx-0.35*u, hy-1.1*u)], INK['near'])
# ---------- a few lit windows at the foot of the near sheet, and a jetty ----------
rgv = np.random.default_rng(21)
for _ in range(17):
    vx = px(rgv.uniform(0.50, 0.92)); vy = YSEA - rgv.uniform(8, 60)*S*(1.0 if rgv.random() < 0.7 else 1.8); wv = rgv.uniform(2.2, 3.4)*S; hv = wv*rgv.uniform(1.1, 1.6)
    a = np.clip(1.3 - np.maximum(np.abs(xx-vx)/wv, np.abs(yy-vy)/hv), 0, 1)
    img += (0.10*np.exp(-((xx-vx)**2+(yy-vy)**2)/(2*(9*S)**2)))[..., None]*np.array([1.0, 0.78, 0.45], f32)
    over(hexc('#ffd98a'), np.clip(a*1.6, 0, 1)*rgv.uniform(0.75, 1.0))
# birds
def bird(bx, by, sz, col):
    im = Image.new('L', (W, W), 0); d_ = ImageDraw.Draw(im)
    d_.line([(bx-sz, by-0.25*sz), (bx-0.45*sz, by-0.55*sz), (bx, by), (bx+0.5*sz, by-0.6*sz), (bx+sz, by-0.2*sz)], fill=255, width=max(int(1.6*S), 1), joint='curve')
    over(col, gaussian_filter(np.asarray(im, f32)/255, 0.5*S))
for (bx, by, sz) in [(1.33, 1.78, 9), (1.40, 1.70, 7), (1.25, 1.67, 6), (-0.16, 1.32, 6), (-0.10, 1.24, 5), (-0.21, 1.20, 4.5)]:
    bird(px(bx), py(by), sz*S, INK['near'])
# ---------- the sea: mirror of everything above, in darker paper; ripples; boat ----------
Hsea = y1w - YSEA
src = img[YSEA-Hsea:YSEA][::-1].copy()                                    # mirror, 1:1
rip = (noise((Hsea, W), (0.8*S, 22*S), 900)*np.linspace(1.5, 9, Hsea)[:, None]*S).astype(np.int32)
idx = np.clip(np.arange(W)[None, :] + rip, 0, W-1)
src = np.take_along_axis(src, idx[..., None].repeat(3, 2), 1)
src = gaussian_filter(src, (1.2*S, 0.6*S, 0))
dep = np.linspace(0, 1, Hsea, dtype=f32)[:, None, None]
seacol = INK['sea'][None, None, :]*(1-dep) + INK['sea2'][None, None, :]*dep
refl = 0.82*(1-0.5*dep)
img[YSEA:y1w] = seacol*(1-refl) + (src*0.62*seacol/seacol.max()+0.22*src)*refl
# torn wave strips
for i, (fr, al) in enumerate([(0.16, 0.20), (0.36, 0.26), (0.58, 0.34), (0.80, 0.45)]):
    edge = YSEA + fr*Hsea + 5*S*gaussian_filter1d(np.random.default_rng(950+i).standard_normal(W), 40*S)*9 + 1.5*S*gaussian_filter1d(np.random.default_rng(960+i).standard_normal(W), 3*S)*2
    a = np.clip(yy - edge[None, :] + 0.5, 0, 1)
    shadow(a, 0.10, 0, -2.5, 2.5); over(INK['sea2']*(1+0.03*noise((W, W), 1.2*S, 970+i))[..., None], a*al)
    lip = np.clip(1 - np.abs(yy - edge[None, :] - 1.2*S)/(1.3*S), 0, 1)
    over(INK['sea']*1.35, 0.35*lip)
# moon glitter: short cream dashes under the moon
for _ in range(210):
    gy = YSEA + rg.uniform(0.01, 0.97)**1.4*Hsea; f = (gy-YSEA)/Hsea
    gx = MX + rg.normal(0, 1)*(14+70*f)*S; wl = rg.uniform(6, 22)*S*(0.5+f); th = rg.uniform(0.7, 1.6)*S*(0.6+0.9*f)
    a = np.clip(1.2 - np.abs(yy-gy)/th, 0, 1)*np.clip(1.2 - np.abs(xx-gx)/wl, 0, 1)
    over(INK['tip'], np.clip(a, 0, 1)*rg.uniform(0.35, 0.85)*(1-0.35*f))
# waterline lip
over(INK['cream'], 0.20*np.clip(1-np.abs(yy-YSEA)/(1.0*S), 0, 1))
# boat
bx, by = px(1.62), YSEA + 0.36*Hsea; b = 15*S
poly([(bx-1.6*b, by), (bx+1.6*b, by), (bx+1.1*b, by+0.55*b), (bx-1.1*b, by+0.55*b)], INK['near'])
poly([(bx-0.1*b, by-0.15*b), (bx-0.1*b, by-2.9*b), (bx+1.25*b, by-0.15*b)], INK['cream'])
poly([(bx-0.25*b, by-0.15*b), (bx-0.25*b, by-2.2*b), (bx-1.0*b, by-0.15*b)], INK['cloud'])
# ---------- box: inner shadow, mat, grain ----------
inwin = (xx >= x0w) & (xx < x1w) & (yy >= y0w) & (yy < y1w)
dl = np.minimum(xx-x0w, yy-y0w)
img *= (1 - 0.30*np.exp(-np.clip(dl, 0, None)/(11*S)))[..., None]
img *= (1 - 0.10*np.exp(-np.clip(np.minimum(x1w-xx, y1w-yy), 0, None)/(6*S)))[..., None]
mat = INK['mat'][None, None, :]*(1+0.018*noise((W, W), 1.0*S, 60)[..., None]+0.012*noise((W, W), 40*S, 61)[..., None])
dout = np.maximum(np.maximum(x0w-xx, xx-x1w), np.maximum(y0w-yy, yy-y1w))
mat = mat*(1+0.05*np.exp(-np.clip(dout, 0, None)/(2.5*S)))[..., None]
out = np.where(inwin[..., None], img, mat)
im = Image.fromarray((np.clip(out, 0, 1)*255+.5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz*S))
DJ = lambda sz: ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(sz*S))
pc = tuple(int(v*255) for v in INK['pencil']); rc = (200, 54, 43)
# pencil rule under the window
ry = y1w + int(13*S)
dr.line([(px(0), ry), (px(2.0), ry)], fill=pc, width=max(int(1.1*S), 1))
def supd(x, y, base, sup, c, sz=11.5):
    wb = dr.textlength(base, font=DJ(sz)); ws = dr.textlength(sup, font=DJ(sz*0.68)) if sup else 0
    x0_ = x-(wb+ws)/2; dr.text((x0_, y), base, font=DJ(sz), fill=c)
    if sup: dr.text((x0_+wb, y-int(0.22*sz*S)), sup, font=DJ(sz*0.68), fill=c)
for xv, lab, sp, c in [(0, '0', '', pc), (X0, 'e', '\u2212e', pc), (1.0, '1', '', rc), (ETA, 'e', '1/e', pc), (2.0, '2', '', pc)]:
    dr.line([(px(xv), ry-int(5*S)), (px(xv), ry+int(6*S))], fill=c, width=max(int(1.3*S), 1))
    supd(px(xv), ry+int(10*S), lab, sp, c)
for xv in np.arange(0.1, 2.0, 0.1):
    dr.line([(px(xv), ry), (px(xv), ry+int(3.5*S))], fill=pc, width=max(int(0.9*S), 1))
ty = y1w + int(48*S)
dr.text((x0w, ty), 'More Than the Shore Loses', font=F('Regular', 40), fill=pc)
l1 = 'One island cut fourteen times. Sheet k is as high above x as one over x to the x to the x …, 2k storeys tall; the paper is the integral.'
l2 = 'Every sheet passes through the red hut. West of it a taller tower adds a ridge behind; east of it a taller tower takes a headland away.'
l3 = 'Only the first cut, from two storeys to four, took more than it gave (the long low headland under the moon); ever after the ridge is the bigger piece of paper.'
for i, l in enumerate((l1, l2, l3)): dr.text((x0w, ty+int((56+23.5*i)*S)), l, font=F('Italic', 17.6), fill=pc)
cap = ('MathOverflow 417026.  Sheets k = 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64, 128, 512 and the limit: horn of height e at x = exp(\u2212e), cliff at x = exp(1/e).  '
       'Gain minus loss checked positive for every k from 2 to 20,000;  it falls off as 2.3777 / k^(5/2).')
dr.text((x0w, ty+int(134*S)), cap, font=DJ(10.6), fill=pc)
rn = 'the hut stands at (1, 1)'
dr.text((x1w, ty+int(8*S)), rn, font=F('Italic', 13.5), fill=rc, anchor='ra')
im.save(OUT); print('saved', OUT)
