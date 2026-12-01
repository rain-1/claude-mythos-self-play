"""Hemp Leaf, and After -- sashiko (white running stitch on indigo cotton).
The cloth is a honeycomb of hexagons of six equilateral triangles; every triangle carries the crease
pattern of the fan: n folds through one corner = 2^n - 1 creases.  Row n of the cloth has n folds.
White thread = valley creases, pale blue = mountain creases (the paper-folding sequence),
red = the one crease the question is about (second fold of the first row that has one).
usage: python3 sashiko.py W out.png"""
import sys, numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy import ndimage as ndi
W = int(sys.argv[1]); out = sys.argv[2]; H = W; S = W/2048.0; SS = 2
rng = np.random.default_rng(5)
# ---------- cloth ----------
Y, X = np.mgrid[0:H, 0:W].astype(np.float32)
def noise(sig, seed, an=(1, 1)):
    n = np.random.default_rng(seed).standard_normal((H, W)).astype(np.float32)
    n = ndi.gaussian_filter(n, (sig*an[0]*S, sig*an[1]*S)); return n/np.abs(n).max()
pitch = 3.2*S
warp = 0.5+0.5*np.sin(2*np.pi*X/pitch + 2.0*noise(40, 1, (6, 1))); weft = 0.5+0.5*np.sin(2*np.pi*Y/pitch + 2.0*noise(40, 2, (1, 6)))
check = ((np.floor(X/pitch)+np.floor(Y/pitch)) % 2)
weave = np.where(check > 0, warp**0.6*(0.80+0.2*weft), weft**0.6*(0.80+0.2*warp))
slub = noise(1.2, 3, (1, 30))*0.5 + noise(1.2, 4, (30, 1))*0.5
dye = noise(260, 5)*0.5 + noise(60, 6)*0.2
base = np.array([0.075, 0.115, 0.265]); hi = np.array([0.16, 0.24, 0.46])
cloth = base[None, None, :] + (hi-base)[None, None, :]*(0.10 + 0.55*weave + 0.35*slub + 0.25*dye)[..., None]
cloth *= (1 - 0.25*np.clip(np.hypot(X-W/2, Y-H/2)/(1.5*W)-0.25, 0, 1))[..., None]
# ---------- geometry ----------
a = 197*S                                     # triangle side = hexagon circumradius
m_top = 120*S; m_side = 96*S
rows = 5
segs = []      # (x0,y0,x1,y1,kind) kind: 0 valley(white) 1 mountain(blue) 2 edge(indigo-light) 3 red
def crease_kind(j):
    while j % 2 == 0: j //= 2
    return 0 if j % 4 == 1 else 1
hexes = []
for r in range(rows):
    n = r
    cy = m_top + a + r*1.5*a
    off = 0 if r % 2 == 0 else np.sqrt(3)/2*a
    for k in range(-3, 8):
        cx = W/2 + (k-2)*np.sqrt(3)*a + off - (np.sqrt(3)/2*a if rows else 0)*0
        hexes.append((cx, cy, n))
xmin, xmax, ymin, ymax = m_side, W-m_side, m_top-30*S, m_top+8*a+30*S
def clipseg(x0, y0, x1, y1):
    # Liang-Barsky to the sewn field
    dx, dy = x1-x0, y1-y0; t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x0-xmin), (dx, xmax-x0), (-dy, y0-ymin), (dy, ymax-y0)):
        if p == 0:
            if q < 0: return None
        else:
            t = q/p
            if p < 0: t0 = max(t0, t)
            else: t1 = min(t1, t)
    if t0 >= t1: return None
    return x0+t0*dx, y0+t0*dy, x0+t1*dx, y0+t1*dy
red_done = False
edges = set()
for (cx, cy, n) in hexes:
    eps = np.pi/3/2**n; h = np.sqrt(3)/2*a
    for t in range(6):
        th0 = np.pi/6 + t*np.pi/3            # corner directions (pointy top)
        # triangle: centre, corner t, corner t+1 ; fan corner = centre; mirror alternate triangles
        if n == 0:
            P = [np.array([cx, cy]), np.array([cx+a*np.cos(th0), cy+a*np.sin(th0)]), np.array([cx+a*np.cos(th0+np.pi/3), cy+a*np.sin(th0+np.pi/3)])]
            G = sum(P)/3
            for i in range(3):
                Mi = (P[(i+1) % 3]+P[(i+2) % 3])/2
                for (p0, p1) in ((P[i], G), (Mi, G)):
                    u = (p1-p0)/np.hypot(*(p1-p0)); q0 = p0+u*6*S; q1 = p1-u*9*S
                    segs.append((q0[0], q0[1], q1[0], q1[1], 0, 1))
        for j in range(1, 2**n):
            phi = j*eps if t % 2 == 0 else np.pi/3 - j*eps
            L = h/np.cos(phi-np.pi/6)
            th = th0 + phi
            # creases made late start further from the centre (leave the middle open, as one does)
            jj = j; lvl = n
            while jj % 2 == 0: jj //= 2; lvl -= 1
            r0 = a*(0.07 + 0.11*(lvl-1))
            kind = crease_kind(j)
            if n == 2 and lvl == 2 and t == 4 and abs(cx-W/2) < 0.5*a: kind = 3
            segs.append((cx+r0*np.cos(th), cy+r0*np.sin(th), cx+(L-5*S)*np.cos(th), cy+(L-5*S)*np.sin(th), kind, lvl))
        # paper edges: spokes to the corners and the rim
        for (p0, p1) in (((cx, cy), (cx+a*np.cos(th0), cy+a*np.sin(th0))), ((cx+a*np.cos(th0), cy+a*np.sin(th0)), (cx+a*np.cos(th0+np.pi/3), cy+a*np.sin(th0+np.pi/3)))):
            key = tuple(sorted((tuple(np.round(p0, 0)), tuple(np.round(p1, 0)))))
            if key in edges: continue
            edges.add(key)
            v = np.array(p1)-np.array(p0); u = v/np.hypot(*v)
            q0 = np.array(p0)+u*a*0.05; q1 = np.array(p1)-u*a*0.0
            segs.append((q0[0], q0[1], q1[0], q1[1], 2, 0))
# ---------- stitches ----------
layer = Image.new('RGBA', (W*SS, H*SS), (0, 0, 0, 0)); d = ImageDraw.Draw(layer)
shadow = Image.new('L', (W*SS, H*SS), 0); sd = ImageDraw.Draw(shadow)
cols = {0: (244, 240, 228), 1: (150, 186, 226), 2: (86, 120, 190), 3: (226, 58, 48)}
nst = 0
def stitch_line(x0, y0, x1, y1, kind, lvl):
    global nst
    c = clipseg(x0, y0, x1, y1)
    if c is None: return
    x0, y0, x1, y1 = c
    L = np.hypot(x1-x0, y1-y0)
    if L < 12*S: return
    sl, gap = (13.5*S, 7.5*S) if kind != 2 else (9*S, 9*S)
    wth = (4.6 if kind in (0, 3) else 4.0 if kind == 1 else 3.2)*S
    k = max(1, int(round((L+gap)/(sl+gap))))
    sl2 = (L - (k-1)*gap*1.0)/k
    ux, uy = (x1-x0)/L, (y1-y0)/L
    for i in range(k):
        s0 = i*(sl2+gap) + rng.normal(0, 0.5*S); s1 = s0 + sl2 + rng.normal(0, 0.7*S)
        jx, jy = rng.normal(0, 0.45*S, 2)
        ax, ay = x0+ux*s0+jx, y0+uy*s0+jy; bx, by = x0+ux*s1+jx, y0+uy*s1+jy
        col = np.array(cols[kind])*rng.uniform(0.93, 1.0)
        sd.line([(ax+1.6*S)*SS, (ay+2.2*S)*SS, (bx+1.6*S)*SS, (by+2.2*S)*SS], fill=255, width=int(wth*SS*1.1))
        d.line([ax*SS, ay*SS, bx*SS, by*SS], fill=tuple(col.astype(int))+(255,), width=int(wth*SS))
        for (px, py) in ((ax, ay), (bx, by)):
            d.ellipse([(px-wth/2)*SS, (py-wth/2)*SS, (px+wth/2)*SS, (py+wth/2)*SS], fill=tuple((col*0.86).astype(int))+(255,))
        # twist highlights along the thread
        nx, ny = -uy, ux
        for tt in np.arange(0.18, 0.9, 0.24):
            mx, my = ax+(bx-ax)*tt, ay+(by-ay)*tt
            d.line([(mx-nx*wth*0.35-ux*1.2*S)*SS, (my-ny*wth*0.35-uy*1.2*S)*SS, (mx+nx*wth*0.35+ux*1.2*S)*SS, (my+ny*wth*0.35+uy*1.2*S)*SS],
                   fill=tuple((col*0.80).astype(int))+(255,), width=max(1, int(0.9*S*SS)))
        nst += 1
for sg in sorted(segs, key=lambda s: (s[4] != 2, s[4] == 3)): stitch_line(*sg)
# hem: a doubled row of stitches round the sewn field
for off in (0, 13*S):
    x0, x1, y0, y1 = xmin-28*S-off, xmax+28*S+off, ymin-28*S-off, ymax+28*S+off
    for (p, q) in (((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))):
        xmin_, xmax_, ymin_, ymax_ = xmin, xmax, ymin, ymax
        xmin, xmax, ymin, ymax = -1e9, 1e9, -1e9, 1e9
        stitch_line(p[0], p[1], q[0], q[1], 0 if off == 0 else 1, 0)
        xmin, xmax, ymin, ymax = xmin_, xmax_, ymin_, ymax_
sh = np.asarray(shadow.resize((W, H), Image.LANCZOS).filter(ImageFilter.GaussianBlur(1.6*S)), np.float32)/255
lay = np.asarray(layer.resize((W, H), Image.LANCZOS), np.float32)/255
img = cloth*(1-0.55*sh[..., None])
# the thread pulls the cloth: faint puckering light around stitches
al = lay[..., 3:4]
puck = ndi.gaussian_filter(lay[..., 3], 5*S)
img = img*(1+0.22*puck[..., None])
img = img*(1-al) + lay[..., :3]*al*(0.92+0.08*weave[..., None])
im = Image.fromarray((np.clip(img, 0, 1)*255).astype(np.uint8))
# ---------- caption: embroidered-label style, plain serif in thread white ----------
d = ImageDraw.Draw(im)
f1 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(46*S))
f2 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(27*S))
d.text((W/2, H-176*S), 'Hemp Leaf, and After', font=f1, fill=(236, 232, 220), anchor='mm')
d.text((W/2, H-120*S), 'top row: every first fold of every triangle at once.  Below: one, two, three, four folds through one corner; 1, 3, 7, 15 creases.',
       font=f2, fill=(170, 186, 222), anchor='mm')
d.text((W/2, H-82*S), 'White stitches fold toward you, pale blue ones away; the red pair is one fold, the second.  The top row is the old hemp-leaf pattern, asanoha, with its lines carried through.',
       font=f2, fill=(170, 186, 222), anchor='mm')
im.save(out); print('saved', out, 'stitches', nst)
