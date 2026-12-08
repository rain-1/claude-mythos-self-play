"""THE ORCHARD (MO 518495).  Front row: a tree at each prime below 100.  Each row behind: a tree at each
root of the next derivative of f(x) = (x-2)(x-3)...(x-97).  Crown radius = 0.42 x the smaller gap to a
neighbour in the row.  Last row: one tree at the mean of the 25 primes, 42.4.
usage: orchard.py W out.png   (W = 3072 final, 768 proof)"""
import sys, numpy as np
sys.path.insert(0, 'math_orchard')
from gouache import *
from roots import all_roots

W0, H0 = 3072, 4096
Wd = int(sys.argv[1]); out = sys.argv[2]; K = Wd/W0
N = 25
ps, R = all_roots(N)
S = Sheet(Wd, int(H0*K), seed=5)
def k(v): return v*K
X0, X1, Y0, Y1 = 110, 2962, 110, 3400
YH, YF, U, D, XM, CX = 1250., 3105., 27.8, 75., 49.5, 1536.
HC = (YF-YH)/U
DZ = 8.0/D
def gx(x, z): return CX + (x-XM)*U/z
def gy(z): return YH + (YF-YH)/z
def zrow(r): return 1 + r*DZ
def zdep(dz_units, z): return z + dz_units/D

C = {n: rgb(h) for n, h in dict(
    sky0='#1f86a8', sky1='#9fd3cf', sky2='#fbe3b0', sun='#fff6cf', cloud='#fdf8ea', cloudsh='#c9b7d6',
    hill0='#a59ccb', hill1='#6f79b3', hill2='#3d6f7a', f1='#ecc85e', f2='#a8c468', f3='#e39a52', f4='#6aa57d', f5='#f3dd8c',
    grass='#b9c75c', grass2='#9db850', earth='#eab07a', till='#d4875a', shade='#7b4b63',
    td='#1c5644', tm='#2e8052', tl='#9ccb4e', fruit='#f58a1f', trunk='#4d3327', navy='#1b3358', red='#e2502b',
    cream='#f6edd9', white='#fffaf0', skin='#e9b48f', blue='#2b5fa8', straw='#f1cf6d').items()}

def rect(d, s, x0, y0, x1, y1): d.rectangle([k(x0)*s, k(y0)*s, k(x1)*s, k(y1)*s], fill=255)
def poly(d, s, pts): d.polygon([(k(x)*s, k(y)*s) for x, y in pts], fill=255)
def ell(d, s, cx, cy, rx, ry): d.ellipse([k(cx-rx)*s, k(cy-ry)*s, k(cx+rx)*s, k(cy+ry)*s], fill=255)

H, Wp = S.H, S.W
pic = S.mask(lambda d, s: rect(d, s, X0, Y0, X1, Y1))
# ---------------- sky ----------------
S.coat(pic*(1-ramp(H, Wp, k(YH), k(YH)+1)), C['sky2'], wobble=0, rim=0)
skym = S.mask(lambda d, s: rect(d, s, X0, Y0, X1, YH+4))
S.spatter(skym, C['sky1'], 1-ramp(H, Wp, k(500), k(YH-40), 0.8), size=k(2.2)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(Y0+250), k(760))), C['sky1'], wobble=0, rim=0)
S.spatter(skym, C['sky0'], (1-ramp(H, Wp, k(Y0), k(820), 0.9))*0.97, size=k(2.4)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(Y0+40), k(330))), C['sky0'], wobble=0, rim=0)
# sun
SX, SY = 640, 560
for r_, o in ((230, 0.16), (170, 0.22)):
    S.coat(S.mask(lambda d, s: ell(d, s, SX, SY, r_, r_))*skym, C['sun'], opacity=o, rim=0)
S.coat(S.mask(lambda d, s: ell(d, s, SX, SY, 112, 112)), C['sun'], rim=0)
# clouds: flat lobes with a lilac belly
rng = np.random.default_rng(11)
def cloud(cx, cy, w, h, n=7, seed=0):
    r = np.random.default_rng(seed)
    lob = [(cx+(i/(n-1)-0.5)*w+r.uniform(-.04, .04)*w, cy-r.uniform(0, 1)*h*0.55*np.sin(np.pi*(i+.5)/n)**0.6, w/n*r.uniform(0.75, 1.25)) for i in range(n)]
    def top(d, s):
        for x, y, rr in lob: ell(d, s, x, y, rr, rr*0.8)
        rect(d, s, cx-w/2, cy-h*0.12, cx+w/2, cy+h*0.16)
        ell(d, s, cx-w/2, cy+h*0.02, h*0.14, h*0.14); ell(d, s, cx+w/2, cy+h*0.02, h*0.14, h*0.14)
    m = S.mask(top)
    S.coat(m, C['cloud'])
    S.coat(m*ramp(H, Wp, k(cy-h*0.05), k(cy+h*0.05)), C['cloudsh'], wobble=0, opacity=0.85, dry=0.25)
    return m
rain_cloud = (2230, 640, 900, 330)
# rain: slanted dry-brush streaks under the big cloud, down to the hills
rx, ry, rw, rh = rain_cloud
def rainfn(d, s): poly(d, s, [(rx-rw*0.36, ry), (rx+rw*0.34, ry), (rx+rw*0.34-190, YH-20), (rx-rw*0.36-190, YH-20)])
rm = S.mask(rainfn)
S.coat(rm, C['hill1'], opacity=0.42, dry=0.55, angle=1.57, wobble=3, rim=0)
cloud(*rain_cloud, n=8, seed=3)
cloud(1330, 380, 520, 170, n=6, seed=5); cloud(2680, 1010, 420, 120, n=5, seed=8); cloud(420, 1040, 560, 130, n=6, seed=9)

# ---------------- hills ----------------
xs_ = np.arange(X0-20, X1+40, 12)
def ridge(base, amp, seed, col, sc=1.0, **kw):
    r = np.random.default_rng(seed)
    y = base - amp*(0.5+0.5*np.sin(xs_/310./sc+r.uniform(0, 6)))*(0.6+0.4*np.sin(xs_/127./sc+r.uniform(0, 6))) - amp*0.25*np.sin(xs_/53./sc+r.uniform(0, 6))
    S.coat(S.mask(lambda d, s: poly(d, s, list(zip(xs_, y))+[(X1+40, YH+30), (X0-20, YH+30)]))*pic, col, **kw)
ridge(YH-50, 230, 1, C['hill0'], 1.6)
ridge(YH-22, 150, 2, C['hill1'], 1.0)
ridge(YH+2, 70, 4, C['hill2'], 0.7)

# ---------------- ground ----------------
gm = S.mask(lambda d, s: rect(d, s, X0, YH, X1, Y1))
S.coat(gm, C['grass'], wobble=0)
S.spatter(gm, C['grass2'], 0.25+0.5*ramp(H, Wp, k(2300), k(Y1)), size=k(2.6)+0.6)
lo = np.array([np.nanmin(R[r]) for r in range(N)]); hi = np.array([np.nanmax(R[r]) for r in range(N)])
def wedges(d, s):
    for i in range(-40, 41, 2):
        poly(d, s, [(CX, YH), (CX+i*150, Y1+40), (CX+(i+1)*150, Y1+40)])
S.coat(S.mask(wedges)*gm*ramp(H, Wp, k(YH+250), k(YH+900)), C['f5'], opacity=0.13, wobble=0, rim=0)
# far patchwork fields (ground coords), back to front
fr = np.random.default_rng(21)
cols = ['f1', 'f2', 'f3', 'f4', 'f5', 'f1', 'f2']
z = 14.0
while z > 1.02:
    dz = z*fr.uniform(0.10, 0.2); z2 = max(z-dz, 1.0)
    x = -320.
    while x < 420:
        w = fr.uniform(22, 80)*min(z, 4)**0.7; c = cols[fr.integers(len(cols))]
        skew = fr.uniform(-6, 6)
        q = [(gx(x, z), gy(z)), (gx(x+w, z), gy(z)), (gx(x+w+skew, z2), gy(z2)), (gx(x+skew, z2), gy(z2))]
        rr_ = int(np.clip((z2-1)/DZ, 0, N-1)); rr2 = int(np.clip((z-1)/DZ, 0, N-1))
        if fr.random() < 0.8 and (z2 > zrow(N)+0.3 or x+w+abs(skew) < min(lo[rr_], lo[rr2])-8 or x-abs(skew) > max(hi[rr_], hi[rr2])+8):
            S.coat(S.mask(lambda d, s: poly(d, s, q))*gm, C[c], wobble=1.2, dry=0.12)
        x += w+fr.uniform(0.5, 3)
    z = z2*0.985
for cx_, z_, w_ in ():
    S.coat(S.mask(lambda d, s: ell(d, s, gx(cx_, z_), gy(z_), w_*U/z_, w_*U/z_*HC/(D*z_)*2.2))*gm, C['hill2'], opacity=0.26, wobble=6, rim=0)
# the plot: bare earth under the triangle of rows
pad = 5.0
hull = [(gx(lo[r]-pad, zdep(-3.5 if r == 0 else 0, zrow(r))), gy(zdep(-3.5 if r == 0 else 0, zrow(r)))) for r in range(N)] + \
       [(gx(lo[-1]-pad, zrow(N+0.3)), gy(zrow(N+0.3))), (gx(hi[-1]+pad, zrow(N+0.3)), gy(zrow(N+0.3)))] + \
       [(gx(hi[r]+pad, zdep(-3.5 if r == 0 else 0, zrow(r))), gy(zdep(-3.5 if r == 0 else 0, zrow(r)))) for r in range(N-1, -1, -1)]
S.coat(S.mask(lambda d, s: poly(d, s, hull)), C['earth'], wobble=2.5)
# tilled strips
def strips(d, s):
    for r in range(N):
        za, zb = zdep(-1.5, zrow(r)), zdep(1.5, zrow(r))
        poly(d, s, [(gx(lo[r]-3.2, za), gy(za)), (gx(hi[r]+3.2, za), gy(za)), (gx(hi[r]+3.2, zb), gy(zb)), (gx(lo[r]-3.2, zb), gy(zb))])
S.coat(S.mask(strips), C['till'], wobble=1.5, dry=0.18)

# ---------------- trees, back to front ----------------
tr = np.random.default_rng(3)
def radius(row):
    g = np.diff(row); n = len(row)
    if n == 1: return np.array([2.3])
    gl = np.r_[g[0], g]; gr = np.r_[g, g[-1]]
    return np.clip(0.42*np.minimum(gl, gr), 0.55, 2.3)
ntree = 0
for r in range(N-1, -1, -1):
    row = R[r, :N-r]; rad = radius(row); z = zrow(r); u = U/z; fy = HC/(D*z)*u   # px per ground unit in depth
    base = [(gx(x, z), gy(z), rr*u) for x, rr in zip(row, rad)]; ntree += len(base)
    TH = 0.5*u  # trunk
    def sh(d, s):
        for (x, y, a), rr in zip(base, rad):
            ell(d, s, x+a*1.25, y+0.5*a*fy/u, a*1.5, max(a*0.62*fy/u, 1.2))
    S.coat(S.mask(sh), C['shade'], opacity=0.78, wobble=1, rim=0)
    def trunk(d, s):
        for x, y, a in base: rect(d, s, x-max(a*0.09, 1), y-TH-a*0.6, x+max(a*0.09, 1), y+1)
    S.coat(S.mask(trunk), C['trunk'], wobble=0, rim=0)
    bl = [[(x+tr.normal(0, .10)*a, y-TH-a*0.95+tr.normal(0, .08)*a, a*tr.uniform(.96, 1.04)) for x, y, a in base]]
    def crown(d, s, f=1.0, ox=0., oy=0.):
        for x, y, a in bl[0]: ell(d, s, x+ox*a, y+oy*a, a*f, a*f*0.94)
    S.coat(S.mask(lambda d, s: crown(d, s)), C['td'], wobble=1.6)
    S.coat(S.mask(lambda d, s: crown(d, s, 0.80, -0.16, -0.15)), C['tm'], wobble=2.2, rim=0)
    S.coat(S.mask(lambda d, s: crown(d, s, 0.50, -0.34, -0.34)), C['tl'], wobble=2.6, rim=0, dry=0.2)
    def fruit(d, s):
        for x, y, a in bl[0]:
            nf = int(2+a*a/(u*u)*2.2)
            for _ in range(nf):
                t, q = tr.uniform(0, 6.283), a*0.8*np.sqrt(tr.uniform(0.02, 1))
                fr_ = max(0.085*u, 1.1)
                ell(d, s, x+q*np.cos(t), y+q*np.sin(t)*0.9, fr_, fr_)
    S.coat(S.mask(fruit), C['fruit'], wobble=0, rim=0)
assert ntree == N*(N+1)//2

# ---------------- the picker and the ladder (front, at the widest gap 89 .. 97) ----------------
def figure(px, py, h, flip=1):
    """a small flat figure, h px tall, feet at (px,py)."""
    def L(parts):
        return lambda d, s: [f(d, s) for f in parts]
    S.coat(S.mask(lambda d, s: ell(d, s, px+h*0.42, py+h*0.03, h*0.5, h*0.07)), C['shade'], opacity=0.78, rim=0)
    S.coat(S.mask(lambda d, s: (poly(d, s, [(px-h*.13, py-h*.52), (px+h*.13, py-h*.52), (px+h*.2, py-h*.1), (px-h*.2, py-h*.1)]))), C['blue'])          # skirt
    S.coat(S.mask(lambda d, s: (rect(d, s, px-h*.09, py-h*.1, px-h*.03, py), rect(d, s, px+h*.03, py-h*.1, px+h*.09, py))), C['navy'], rim=0)
    S.coat(S.mask(lambda d, s: (poly(d, s, [(px-h*.12, py-h*.78), (px+h*.12, py-h*.78), (px+h*.13, py-h*.5), (px-h*.13, py-h*.5)]),
                                poly(d, s, [(px+flip*h*.10, py-h*.77), (px+flip*h*.30, py-h*.92), (px+flip*h*.34, py-h*.87), (px+flip*h*.12, py-h*.66)]))), C['white'])  # blouse + raised arm
    S.coat(S.mask(lambda d, s: (ell(d, s, px, py-h*.86, h*.075, h*.085), ell(d, s, px+flip*h*.34, py-h*.92, h*.035, h*.035))), C['skin'], rim=0)
    S.coat(S.mask(lambda d, s: (ell(d, s, px, py-h*.925, h*.17, h*.045), ell(d, s, px, py-h*.95, h*.08, h*.05))), C['straw'], rim=0)
    S.coat(S.mask(lambda d, s: poly(d, s, [(px-flip*h*.32, py-h*.2), (px-flip*h*.12, py-h*.2), (px-flip*h*.15, py), (px-flip*h*.29, py)])), C['straw'])   # basket
    S.coat(S.mask(lambda d, s: [ell(d, s, px-flip*h*(.16+.05*i), py-h*.22, h*.035, h*.035) for i in range(3)]), C['fruit'], rim=0)
zf = 0.95
figure(gx(92.6, zf), gy(zf), 6.0*U/zf, flip=1)

# ---------------- stakes with the primes ----------------
items = [(gx(p, 1.0), gy(0.957)+18, str(p), 'JosefinSans[wght].ttf', 30, 'mt', 700) for p in ps]
S.coat(S.text_mask([tuple(k(v) if i in (0, 1, 4) else v for i, v in enumerate(it)) for it in items]), C['navy'], wobble=0, rim=0)

# ---------------- frame + type ----------------
frame = 1-pic
S.coat(frame, S.paper, wobble=0, rim=0, drag=0.0, mottle=0.012)
T = lambda its: S.text_mask([tuple(k(v) if i in (0, 1, 4, 7) else v for i, v in enumerate(it)) for it in its])
S.coat(T([(CX, 3462, 'THE ORCHARD', 'Limelight-Regular.ttf', 300, 'mt')]), C['navy'], wobble=0.8)
S.coat(T([(CX, 3800, 'IS PLANTED BY DIFFERENTIATION', 'JosefinSans[wght].ttf', 92, 'mt', 700, 14)]), C['red'], wobble=0.6, rim=0)
S.coat(T([(CX, 3916, 'FRONT ROW: THE 25 PRIMES BELOW 100   —   EACH ROW BEHIND: THE ROOTS OF THE NEXT DERIVATIVE   —   LAST TREE: THEIR MEAN', 'JosefinSans[wght].ttf', 38, 'mt', 600, 3)]), C['navy'], wobble=0, rim=0)
save(S.finish(), out)
print('trees', ntree)
