"""TWELVE TOWNS (MO 212361).  A round lake with a town at each vertex of a regular 12-gon, a ferry line
between every two towns (66), a buoy at every place where lines cross: 301 places, not the 495 a
generic convex 12-gon needs.  Buoy size/colour = how many lines meet there (2, 3, 4; the 6-fold centre is
an island with a light).  The view is a true perspective: a projective map keeps lines, convexity and
concurrency, so the picture itself is a convex 12-gon with 301 crossing points.
usage: lake.py W out.png   (W = 4096 final)"""
import sys, numpy as np, itertools, math
from gouache import *

W0, H0 = 4096, 3072
Wd = int(sys.argv[1]); out = sys.argv[2]; K = Wd/W0
NV = 12
S = Sheet(Wd, int(H0*K), seed=12)
def k(v): return v*K
X0, X1, Y0, Y1 = 110, 3986, 110, 2610
CX, YH, F, HC, ZC = 2048., 400., 3350., 0.79, 2.38
def P(X, Z): return (CX+F*X/Z, YH+F*HC/Z)
def Pl(x, y):
    """lake coords (unit disc, y>0 = far) -> screen"""
    return P(x, ZC+y)
def sc(y): return F/(ZC+y)       # px per lake unit at lake-y

# ---------- the mathematics ----------
OFF = math.radians(15)
V = [(math.cos(OFF+2*math.pi*j/NV), math.sin(OFF+2*math.pi*j/NV)) for j in range(NV)]
def cross(a, b, c, d):
    p, r = np.array(V[a]), np.array(V[c])-np.array(V[a]); q, s_ = np.array(V[b]), np.array(V[d])-np.array(V[b])
    t = ((q[0]-p[0])*s_[1]-(q[1]-p[1])*s_[0])/(r[0]*s_[1]-r[1]*s_[0]); return p+t*r
pts = {}
for a, b, c, d in itertools.combinations(range(NV), 4):
    x = cross(a, b, c, d); key = (round(x[0]*1e7), round(x[1]*1e7))
    pts.setdefault(key, set()).update([(a, c), (b, d)])
buoys = [(kx/1e7, ky/1e7, len(v)) for (kx, ky), v in pts.items()]
mult = {}
for b in buoys: mult[b[2]] = mult.get(b[2], 0)+1
print('crossing points', len(buoys), 'generic', math.comb(NV, 4), 'by multiplicity', dict(sorted(mult.items())))
assert sum(math.comb(m, 2)*c for m, c in mult.items()) == math.comb(NV, 4)

C = {n: rgb(h) for n, h in dict(
    sky0='#f39a5b', sky1='#f9c77e', sky2='#fdebbd', sun='#fff7d6', m0='#c98bb0', m1='#8c62a8', m2='#5a4a8f', snow='#fbf3e4',
    g0='#3f8f62', g1='#2c6e52', g2='#7fb663', g3='#a9cc6b', sand='#f3dca0', w0='#13708f', w1='#2a9aa8', w2='#8fd3c8', mist='#fdf3df',
    lane='#fdfaf0', red='#e2502b', yel='#f7c531', navy='#17335c', white='#fffaf0', roof='#d9532c', wall='#fbeedd', wall2='#f4c9a8', wall3='#f3d778',
    cyp='#163f3a', cyp2='#24594a', terr='#d98a5f', stone='#f0dfc0', skin='#e6ab84', dress='#f6c443', hat='#f7e3a1', blue='#2b5fa8', shade='#0f4c66', cream='#f6edd9').items()}
def rect(d, s, x0, y0, x1, y1): d.rectangle([k(x0)*s, k(y0)*s, k(x1)*s, k(y1)*s], fill=255)
def poly(d, s, pts_): d.polygon([(k(x)*s, k(y)*s) for x, y in pts_], fill=255)
def ell(d, s, cx, cy, rx, ry): d.ellipse([k(cx-rx)*s, k(cy-ry)*s, k(cx+rx)*s, k(cy+ry)*s], fill=255)
def line(d, s, p, q, w): d.line([k(p[0])*s, k(p[1])*s, k(q[0])*s, k(q[1])*s], fill=255, width=max(1, int(round(k(w)*s))))
H, Wp = S.H, S.W
pic = S.mask(lambda d, s: rect(d, s, X0, Y0, X1, Y1))
circ = lambda r: [Pl(r*math.cos(t), r*math.sin(t)) for t in np.linspace(0, 2*math.pi, 400)]

# ---------- sky ----------
S.coat(pic, C['sky2'], wobble=0, rim=0)
skym = S.mask(lambda d, s: rect(d, s, X0, Y0, X1, 1300))
S.spatter(skym, C['sky1'], 1-ramp(H, Wp, k(330), k(900), 0.8), size=k(2.4)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(200), k(520))), C['sky1'], wobble=0, rim=0)
S.spatter(skym, C['sky0'], (1-ramp(H, Wp, k(Y0), k(560), 0.9))*0.95, size=k(2.6)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(Y0), k(250))), C['sky0'], wobble=0, rim=0)
SX, SY = 2760, 560
for r_, o in ((330, 0.2), (250, 0.3)):
    S.coat(S.mask(lambda d, s: ell(d, s, SX, SY, r_, r_))*skym, C['sun'], opacity=o, rim=0)
S.coat(S.mask(lambda d, s: ell(d, s, SX, SY, 170, 170)), C['sun'], rim=0)
def cloud(cx, cy, w, h, n=7, seed=0, col='white', belly='m0'):
    r = np.random.default_rng(seed)
    lob = [(cx+(i/(n-1)-0.5)*w+r.uniform(-.04, .04)*w, cy-r.uniform(0, 1)*h*0.55*np.sin(np.pi*(i+.5)/n)**0.6, w/n*r.uniform(0.75, 1.25)) for i in range(n)]
    def top(d, s):
        for x, y, rr in lob: ell(d, s, x, y, rr, rr*0.8)
        rect(d, s, cx-w/2, cy-h*0.12, cx+w/2, cy+h*0.16)
        ell(d, s, cx-w/2, cy+h*0.02, h*0.14, h*0.14); ell(d, s, cx+w/2, cy+h*0.02, h*0.14, h*0.14)
    m = S.mask(top); S.coat(m, C[col])
    S.coat(m*ramp(H, Wp, k(cy-h*0.05), k(cy+h*0.05)), C[belly], wobble=0, opacity=0.8, dry=0.25)
cloud(900, 420, 760, 220, 8, 2); cloud(1960, 300, 420, 120, 5, 4); cloud(3500, 330, 520, 150, 6, 6)
# birds
def birds(d, s):
    r = np.random.default_rng(8)
    for i in range(9):
        x, y, a = 1450+i*62+r.uniform(-14, 14), 640-abs(i-3)*30+r.uniform(-8, 8), r.uniform(13, 19)
        line(d, s, (x-a, y-a*0.45), (x, y), 4.5); line(d, s, (x, y), (x+a, y-a*0.5), 4.5)
S.coat(S.mask(birds), C['m2'], wobble=0, rim=0)

# ---------- mountains ----------
xs_ = np.arange(X0-20, X1+40, 10)
def ridge(base, amp, seed, col, scx=1.0, sharp=1.0, snowline=None, **kw):
    r = np.random.default_rng(seed)
    y = np.zeros_like(xs_, dtype=float)
    for j in range(5):
        y += amp*0.5**j*np.abs(np.sin(xs_/(420.*scx)*1.9**j+r.uniform(0, 6)))**sharp
    y = base - y*0.62
    m = S.mask(lambda d, s: poly(d, s, list(zip(xs_, y))+[(X1+40, 1400), (X0-20, 1400)]))*pic
    S.coat(m, col, **kw)
    if snowline:
        cap = S.mask(lambda d, s: poly(d, s, list(zip(xs_, y))+[(X1+40, snowline), (X0-20, snowline)]))
        tri = np.abs(((np.arange(Wp)/k(64.)) % 1.0)-0.5)*2
        yy_ = np.arange(H, dtype=np.float32)[:, None]
        S.coat(m*np.clip((k(snowline)-k(150)*tri[None, :]-yy_)/2.0, 0, 1), C['snow'], wobble=3, rim=0)
        # shaded east faces
        S.coat(m*np.clip(S.noise(0, aniso=(k(140), k(30)), key='face')*3, 0, 1), C['m2'], opacity=0.28, wobble=0, rim=0)
ridge(1040, 540, 3, C['m0'], 1.5, 1.4)
ridge(1100, 600, 5, C['m1'], 1.0, 1.7, snowline=770)
ridge(1150, 290, 7, C['m2'], 0.6, 1.2)

# ---------- land ----------
gm = S.mask(lambda d, s: rect(d, s, X0, 1110, X1, Y1))
ridge(1175, 110, 9, C['g1'], 0.45, 1.0)
S.coat(S.mask(lambda d, s: rect(d, s, X0, 1160, X1, Y1)), C['g0'], wobble=3)
S.spatter(gm*ramp(H, Wp, k(1160), k(1161)), C['g2'], 0.15+0.75*ramp(H, Wp, k(1500), k(2500)), size=k(2.8)+0.6)
# terraced fields round the lake: rings in lake coordinates
fr = np.random.default_rng(5)
for ring, (r0, r1) in enumerate(((1.10, 1.32), (1.36, 1.62), (1.66, 2.0))):
    t = fr.uniform(0, 1)
    while t < 2*math.pi+0.2:
        dt = fr.uniform(0.12, 0.34)
        if fr.random() < 0.6:
            arc = np.linspace(t, t+dt, 12)
            q = [Pl(r1*math.cos(a), r1*math.sin(a)) for a in arc]+[Pl(r0*math.cos(a), r0*math.sin(a)) for a in arc[::-1]]
            S.coat(S.mask(lambda d, s: poly(d, s, q))*gm, C[['g3', 'g2', 'wall3', 'g1', 'g3'][fr.integers(5)]], wobble=2, dry=0.15, opacity=0.9)
        t += dt+0.02
# ---------- lake ----------
S.coat(S.mask(lambda d, s: poly(d, s, circ(1.045))), C['sand'], wobble=2)
lakem = S.mask(lambda d, s: poly(d, s, circ(1.0)))
lakem = S.wobble(lakem, 1.5)
S.coat(lakem, C['w1'], wobble=0)
ya, yb = Pl(0, 1)[1], Pl(0, -1)[1]
S.spatter(lakem, C['w0'], ramp(H, Wp, k(ya+150), k(yb-80), 0.8), size=k(2.8)+0.6)
S.coat(lakem*ramp(H, Wp, k(yb-420), k(yb+60)), C['w0'], wobble=0, rim=0)
S.spatter(lakem, C['w2'], (1-ramp(H, Wp, k(ya), k(ya+420), 0.7))*0.95, size=k(2.4)+0.6)
S.coat(lakem*(1-ramp(H, Wp, k(ya+10), k(ya+130))), C['w2'], wobble=0, rim=0)
# sun road
S.coat(lakem*S.mask(lambda d, s: poly(d, s, [(SX-60, ya), (SX+60, ya), (SX+330, yb), (SX-10, yb)])), C['sun'], opacity=0.5, dry=0.62, wobble=0, rim=0)

# ---------- ferry lines ----------
def lanes(d, s):
    for a, b in itertools.combinations(range(NV), 2):
        p, q = np.array(V[a]), np.array(V[b]); n = 28
        for i in range(n):
            u, v = p+(q-p)*i/n, p+(q-p)*(i+1)/n
            line(d, s, Pl(*u), Pl(*v), max(0.0038*sc((u[1]+v[1])/2), 2.0))
S.coat(S.mask(lanes)*lakem, C['lane'], wobble=0, rim=0, opacity=0.92)
# ---------- buoys (far to near) ----------
buoys.sort(key=lambda b: -b[1])
RAD = {2: 0.0085, 3: 0.0125, 4: 0.0165}
COL = {2: 'red', 3: 'yel', 4: 'white'}
def refl(d, s):
    for x, y, m in buoys:
        if m in RAD:
            px, py = Pl(x, y); r = RAD[m]*sc(y); ell(d, s, px+r*0.5, py+r*0.75, r*1.25, r*0.5)
S.coat(S.mask(refl), C['shade'], opacity=0.55, wobble=0, rim=0)
for m in (2, 3, 4):
    def bu(d, s, f=1.0, oy=0.):
        for x, y, mm in buoys:
            if mm == m:
                px, py = Pl(x, y); r = RAD[m]*sc(y); ell(d, s, px, py-r*0.35+oy*r, r*f, r*f)
    if m == 4: S.coat(S.mask(lambda d, s: bu(d, s, 1.28)), C['navy'], wobble=0, rim=0)
    S.coat(S.mask(bu), C[COL[m]], wobble=0, rim=0)
    if m == 4: S.coat(S.mask(lambda d, s: bu(d, s, 0.45)), C['red'], wobble=0, rim=0)
# the island at the centre (6 lines) with its light
px, py = Pl(0, 0); u = sc(0)
S.coat(S.mask(lambda d, s: ell(d, s, px+u*0.02, py+u*0.012, u*0.075, u*0.02)), C['shade'], opacity=0.55, rim=0)
S.coat(S.mask(lambda d, s: ell(d, s, px, py, u*0.058, u*0.019)), C['sand'])
S.coat(S.mask(lambda d, s: ell(d, s, px, py-u*0.008, u*0.04, u*0.014)), C['g2'])
S.coat(S.mask(lambda d, s: poly(d, s, [(px-u*.011, py-u*.005), (px+u*.011, py-u*.005), (px+u*.007, py-u*.085), (px-u*.007, py-u*.085)])), C['white'], wobble=0.5)
S.coat(S.mask(lambda d, s: (rect(d, s, px-u*.0095, py-u*.04, px+u*.0095, py-u*.026), rect(d, s, px-u*.008, py-u*.068, px+u*.008, py-u*.056),
                            poly(d, s, [(px-u*.011, py-u*.097), (px+u*.011, py-u*.097), (px, py-u*.118)]))), C['red'], wobble=0, rim=0)
S.coat(S.mask(lambda d, s: rect(d, s, px-u*.0085, py-u*.097, px+u*.0085, py-u*.085)), C['yel'], wobble=0, rim=0)

# ---------- towns (far to near) ----------
tr = np.random.default_rng(4)
ROM = ['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII']
labels = []
order = sorted(range(NV), key=lambda j: -V[j][1])
for j in order:
    vx, vy = V[j]; u = sc(vy*1.1)
    base = Pl(vx*1.0, vy*1.0)
    # jetty
    S.coat(S.mask(lambda d, s: line(d, s, Pl(vx*1.05, vy*1.05), Pl(vx*0.985, vy*0.985), 0.012*u)), C['stone'], wobble=0, rim=0)
    houses = []
    for i in range(9):
        a = math.atan2(vy, vx)+tr.uniform(-0.115, 0.115); rr = tr.uniform(1.075, 1.2)
        houses.append((rr*math.cos(a), rr*math.sin(a), tr.uniform(0.034, 0.05), tr.uniform(0.03, 0.05), tr.integers(3)))
    houses.sort(key=lambda h_: -h_[1])
    tower = (1.12*vx, 1.12*vy)
    for hi_, (hx, hy, hw, hh, ci) in enumerate(houses):
        x, y = Pl(hx, hy); uu = sc(hy); w_, h_ = hw*uu, hh*uu
        S.coat(S.mask(lambda d, s: rect(d, s, x-w_/2, y-h_, x+w_/2, y)), C[['wall', 'wall2', 'wall3'][ci]], wobble=0.5, rim=0)
        S.coat(S.mask(lambda d, s: rect(d, s, x+w_*0.12, y-h_, x+w_/2, y)), C['m0'], opacity=0.35, wobble=0, rim=0)
        S.coat(S.mask(lambda d, s: poly(d, s, [(x-w_*0.62, y-h_), (x+w_*0.62, y-h_), (x+w_*0.2, y-h_-w_*0.42), (x-w_*0.2, y-h_-w_*0.42)])), C['roof'], wobble=0.5, rim=0)
        S.coat(S.mask(lambda d, s: [rect(d, s, x-w_*0.3+q*w_*0.3, y-h_*0.62, x-w_*0.3+q*w_*0.3+w_*0.11, y-h_*0.3) for q in range(2)]), C['navy'], wobble=0, rim=0)
        if hi_ == 4:   # campanile
            x, y = Pl(*tower); uu = sc(tower[1]); w_, h_ = 0.02*uu, 0.125*uu
            S.coat(S.mask(lambda d, s: rect(d, s, x-w_/2, y-h_, x+w_/2, y)), C['wall'], wobble=0.5, rim=0)
            S.coat(S.mask(lambda d, s: rect(d, s, x+w_*0.1, y-h_, x+w_/2, y)), C['m0'], opacity=0.35, wobble=0, rim=0)
            S.coat(S.mask(lambda d, s: (poly(d, s, [(x-w_*0.7, y-h_), (x+w_*0.7, y-h_), (x, y-h_-w_*1.5)]), rect(d, s, x-w_*0.2, y-h_*0.9, x+w_*0.2, y-h_*0.74))), C['roof'], wobble=0, rim=0)
    lx, ly = Pl(vx*1.33, vy*1.33+0.0)
    labels.append((lx, ly, ROM[(2-j) % 12], 'Limelight-Regular.ttf', max(0.05*sc(vy*1.3), 44), 'mm'))
T = lambda its: S.text_mask([tuple(k(v) if i in (0, 1, 4, 7) else v for i, v in enumerate(it)) for it in its])


# ---------- ferries on a few lines (ornament) ----------
def ferry(a, b, t):
    p, q = np.array(V[a]), np.array(V[b]); x, y = p+(q-p)*t; px, py = Pl(x, y); u = sc(y)
    dirx = 1 if (Pl(*q)[0] > Pl(*p)[0]) else -1; L = 0.05*u
    S.coat(S.mask(lambda d, s: poly(d, s, [(px-L, py-L*.16), (px+L, py-L*.16), (px+L*.8, py+L*.08), (px-L*.8, py+L*.08)])), C['navy'], wobble=0.4, rim=0)
    S.coat(S.mask(lambda d, s: rect(d, s, px-L*.6, py-L*.42, px+L*.5, py-L*.16)), C['white'], wobble=0.3, rim=0)
    S.coat(S.mask(lambda d, s: rect(d, s, px-L*.12, py-L*.75, px+L*.1, py-L*.42)), C['red'], wobble=0, rim=0)
    S.coat(S.mask(lambda d, s: [ell(d, s, px-dirx*L*(.3+.42*i), py-L*(.95+.2*i), L*(.16+.07*i), L*(.12+.05*i)) for i in range(3)]), C['white'], opacity=0.8, wobble=1, rim=0)
for a, b, t in ((0, 5, 0.30), (3, 10, 0.44), (7, 9, 0.5), (11, 4, 0.71), (8, 1, 0.19), (6, 2, 0.83)):
    ferry(a, b, t)

# mist along the far shore
S.spatter(pic, C['mist'], np.exp(-((np.arange(H)[:, None]-k(1150))/k(24.))**2)*0.22*np.ones((1, Wp)), size=k(3)+0.6)

# ---------- foreground: cypresses right, terrace and two figures left ----------
def cypress(x, y, h, w):
    pts_ = [(x+w*0.5*math.sin(math.pi*t)**0.75*sgn*(1+0.08*math.sin(t*37+x)), y-h*t) for sgn in (1,) for t in np.linspace(0, 1, 40)] + \
           [(x-w*0.5*math.sin(math.pi*t)**0.75*(1+0.08*math.sin(t*29+x)), y-h*t) for t in np.linspace(1, 0, 40)]
    S.coat(S.mask(lambda d, s: poly(d, s, pts_)), C['cyp'], wobble=3)
    S.coat(S.mask(lambda d, s: poly(d, s, [(px_-w*0.2, py_) if i < 40 else (px_+w*0.15, py_) for i, (px_, py_) in enumerate(pts_)]))*S.mask(lambda d, s: poly(d, s, pts_)), C['cyp2'], wobble=3, dry=0.3, angle=1.57, rim=0)
cypress(3800, 2660, 1480, 230); cypress(3610, 2660, 980, 180); cypress(3925, 2660, 860, 170)
# terrace
S.coat(S.mask(lambda d, s: poly(d, s, [(X0, 2330), (1250, 2440), (1250, Y1), (X0, Y1)])), C['terr'], wobble=1.5)
S.coat(S.mask(lambda d, s: poly(d, s, [(X0, 2270), (1270, 2385), (1270, 2445), (X0, 2335)])), C['stone'], wobble=1.2)
S.coat(S.mask(lambda d, s: [poly(d, s, [(x, 2335+(x-X0)*0.0965), (x+34, 2338+(x-X0)*0.0965), (x+34, 2500), (x, 2500)]) for x in range(X0+40, 1240, 150)]), C['stone'], wobble=1, rim=0)
def person(px, py, h, kind):
    sh = lambda f, col, **kw: S.coat(S.mask(f), C[col], **{'wobble': 1.0, **kw})
    if kind == 'w':
        sh(lambda d, s: (rect(d, s, px-h*.07, py-h*.3, px-h*.02, py), rect(d, s, px+h*.02, py-h*.3, px+h*.07, py)), 'skin', rim=0)
        sh(lambda d, s: poly(d, s, [(px-h*.085, py-h*.80), (px+h*.085, py-h*.80), (px+h*.07, py-h*.60), (px+h*.21, py-h*.26), (px-h*.21, py-h*.26), (px-h*.07, py-h*.60)]), 'dress')
        sh(lambda d, s: poly(d, s, [(px+h*.02, py-h*.80), (px+h*.085, py-h*.80), (px+h*.07, py-h*.60), (px+h*.21, py-h*.26), (px+h*.08, py-h*.26)]), 'terr', opacity=0.35, rim=0)
        sh(lambda d, s: (poly(d, s, [(px-h*.085, py-h*.79), (px-h*.13, py-h*.57), (px-h*.10, py-h*.56), (px-h*.06, py-h*.74)]),
                         poly(d, s, [(px+h*.085, py-h*.79), (px+h*.2, py-h*.93), (px+h*.17, py-h*.96), (px+h*.05, py-h*.80)]), rect(d, s, px-h*.025, py-h*.85, px+h*.025, py-h*.79)), 'skin', rim=0)
        sh(lambda d, s: ell(d, s, px, py-h*.895, h*.058, h*.062), 'navy', rim=0)
        sh(lambda d, s: ell(d, s, px+h*.01, py-h*.945, h*.19, h*.05), 'hat')
        sh(lambda d, s: ell(d, s, px+h*.01, py-h*.965, h*.085, h*.05), 'hat', rim=0)
        sh(lambda d, s: rect(d, s, px-h*.075, py-h*.957, px+h*.095, py-h*.94), 'red', rim=0, wobble=0)
        sh(lambda d, s: (ell(d, s, px-h*.045, py, h*.04, h*.014), ell(d, s, px+h*.045, py, h*.04, h*.014)), 'red', rim=0)
    else:
        sh(lambda d, s: (poly(d, s, [(px-h*.09, py-h*.5), (px, py-h*.5), (px-h*.01, py), (px-h*.085, py)]), poly(d, s, [(px, py-h*.5), (px+h*.09, py-h*.5), (px+h*.085, py), (px+h*.01, py)])), 'navy')
        sh(lambda d, s: poly(d, s, [(px-h*.10, py-h*.83), (px+h*.10, py-h*.83), (px+h*.09, py-h*.48), (px-h*.09, py-h*.48)]), 'white')
        sh(lambda d, s: poly(d, s, [(px+h*.03, py-h*.83), (px+h*.10, py-h*.83), (px+h*.09, py-h*.48), (px+h*.04, py-h*.48)]), 'm0', opacity=0.4, rim=0)
        sh(lambda d, s: (poly(d, s, [(px+h*.10, py-h*.82), (px+h*.33, py-h*.74), (px+h*.32, py-h*.70), (px+h*.09, py-h*.75)]),
                         poly(d, s, [(px-h*.10, py-h*.82), (px-h*.135, py-h*.52), (px-h*.10, py-h*.52), (px-h*.07, py-h*.76)])), 'white', rim=0)
        sh(lambda d, s: (ell(d, s, px+h*.345, py-h*.715, h*.025, h*.02), ell(d, s, px-h*.118, py-h*.5, h*.022, h*.024), rect(d, s, px-h*.025, py-h*.87, px+h*.025, py-h*.82), ell(d, s, px, py-h*.905, h*.052, h*.06)), 'skin', rim=0)
        sh(lambda d, s: (ell(d, s, px, py-h*.93, h*.056, h*.045)), 'cyp', rim=0)
        sh(lambda d, s: (ell(d, s, px-h*.05, py, h*.05, h*.016), ell(d, s, px+h*.05, py, h*.05, h*.016)), 'cyp', rim=0)
    S.coat(S.mask(lambda d, s: ell(d, s, px+h*.3, py+h*.012, h*.36, h*.03)), C['m2'], opacity=0.35, rim=0)
person(520, 2585, 520, 'w'); person(800, 2590, 560, 'm')

# ---------- frame + type ----------
S.coat(1-pic, S.paper, wobble=0, rim=0, drag=0.0, mottle=0.012)
S.coat(T([(X0-6, 2655, 'TWELVE TOWNS', 'Limelight-Regular.ttf', 285, 'lt')]), C['navy'], wobble=0.8)
S.coat(T([(X1, 2690, '66 FERRY LINES', 'JosefinSans[wght].ttf', 104, 'rt', 700, 12), (X1, 2812, 'ONLY 301 CROSSINGS', 'JosefinSans[wght].ttf', 104, 'rt', 700, 12)]), C['red'], wobble=0.6, rim=0)
S.coat(T([(CX, 2972, 'A GENERIC SHORE NEEDS 495 BUOYS   —   ON A CIRCLE 194 ARE SPARED:  228 CROSSINGS OF TWO LINES, 60 OF THREE, 12 OF FOUR, ONE ISLAND OF SIX', 'JosefinSans[wght].ttf', 38, 'mt', 600, 2)]), C['navy'], wobble=0, rim=0)
save(S.finish(), out)
