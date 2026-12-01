"""Every Fold That Cannot Be Bettered By Nudging -- two-drum risograph (yellow + bright red) with a blue key.
Each specimen is a local minimum of the silhouette area found by the search (math_folds/), drawn at one
common scale.  Ink is laid once per layer of paper, so depth of colour = number of layers.
usage: python3 riso.py W out.png"""
import sys, numpy as np, json
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy import ndimage as ndi
sys.path.insert(0, 'math_folds')
import folds
from shapely.geometry import Polygon
from shapely.ops import unary_union
W = int(sys.argv[1]); out = sys.argv[2]; H = W; S = W/2048.0; SS = 2
spec = json.load(open('math_folds/specimens.json'))     # rows: list of rows; each row list of {params, area, label}
# ---------- plates (float coverage) ----------
ylw = np.zeros((H*SS, W*SS), np.float32); red = np.zeros((H*SS, W*SS), np.float32)
key = Image.new('L', (W*SS, H*SS), 0); kd = ImageDraw.Draw(key)
def rot(P, a): c, s = np.cos(a), np.sin(a); return P @ np.array([[c, s], [-s, c]])
def normalise(pieces):
    U = unary_union([Polygon(p) for p in pieces]).buffer(1e-9)
    hull = np.array(U.convex_hull.exterior.coords)[:-1]
    # longest hull edge to the bottom, horizontal
    e = np.roll(hull, -1, 0) - hull; L = np.hypot(e[:, 0], e[:, 1]); i = np.argmax(L)
    a = -np.arctan2(e[i, 1], e[i, 0])
    Q = [rot(p, a) for p in pieces]; hh = rot(hull, a)
    if hh[:, 1].mean() < hh[i, 1]: Q = [p*np.array([1, -1]) for p in Q]; hh = hh*np.array([1, -1])
    lo = hh.min(0); hi = hh.max(0); c = (lo+hi)/2
    return [p-c for p in Q], (hi-lo), U.area
def addpoly(plate, P, val):
    m = Image.new('L', (plate.shape[1], plate.shape[0]), 0)
    x0, y0 = np.floor(P.min(0)).astype(int)-2; x1, y1 = np.ceil(P.max(0)).astype(int)+2
    m = Image.new('L', (x1-x0, y1-y0), 0); ImageDraw.Draw(m).polygon([tuple(q) for q in (P-[x0, y0])], fill=255)
    a = np.asarray(m, np.float32)/255
    X0, Y0 = max(x0, 0), max(y0, 0); X1, Y1 = min(x1, plate.shape[1]), min(y1, plate.shape[0])
    plate[Y0:Y1, X0:X1] += a[Y0-y0:Y1-y0, X0-x0:X1-x0]*val
f_num = ImageFont.truetype('/usr/share/fonts/opentype/inter/Inter-SemiBold.otf', int(30*S*SS))
f_sm = ImageFont.truetype('/usr/share/fonts/opentype/inter/Inter-Regular.otf', int(21*S*SS))
f_t = ImageFont.truetype('/usr/share/fonts/opentype/inter/Inter-Black.otf', int(64*S*SS))
f_it = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(29*S*SS))
scale = spec.get('scale', 300)*S*SS
y = 250*S*SS
champs = []
for row in spec['rows']:
    k = len(row['items']); rowh = row['height']*S*SS
    xs = [(W*SS)*(i+0.5)/k for i in range(k)] if 'xs' not in row else [x*S*SS for x in row['xs']]
    if row['title']:
        kd.text((70*S*SS, y+12*S*SS), row['title'], font=f_sm, fill=255, anchor='lm')
        kd.line([70*S*SS, y+34*S*SS, (W-70*S)*SS, y+34*S*SS], fill=255, width=int(2*S*SS))
    for it, cx in zip(row['items'], xs):
        pieces = folds.run(it['params'])[-1] if it['params'] is not None else [folds.tri()]
        Q, ext, ar = normalise(pieces)
        cy = y + rowh - 112*S*SS - ext[1]/2*scale
        for p in Q:
            P = p*np.array([1, -1])*scale + [cx, cy]
            addpoly(ylw, P, 1.0)
            if it.get('champ'): champs.append(P)
        U = unary_union([Polygon(p) for p in Q]).buffer(1e-9)
        geoms = [U] if U.geom_type == 'Polygon' else list(U.geoms)
        for g in geoms:
            E = np.array(g.exterior.coords)*np.array([1, -1])*scale + [cx, cy]
            kd.line([tuple(q) for q in E], fill=255, width=int(2.4*S*SS), joint='curve')
        # paper edges inside (layer boundaries), thin
        for p in Q:
            E = p*np.array([1, -1])*scale + [cx, cy]
            kd.line([tuple(q) for q in E]+[tuple(E[0])], fill=120, width=int(1.0*S*SS))
        kd.text((cx, y+rowh-62*S*SS), it['label'], font=f_num, fill=255, anchor='mm')
        if it.get('sub'): kd.text((cx, y+rowh-26*S*SS), it['sub'], font=f_sm, fill=255, anchor='mm')
    y += rowh
# colour key: one square per number of layers
for kk in range(1, 9):
    x0 = (1560+kk*46)*S*SS; y0 = 150*S*SS; q = 40*S*SS
    ylw[int(y0):int(y0+q), int(x0):int(x0+q)] += kk
    kd.rectangle([x0, y0, x0+q, y0+q], outline=255, width=int(1.5*S*SS))
    kd.text((x0+q/2, y0+q+18*S*SS), str(kk), font=f_sm, fill=255, anchor='mm')
kd.text((1606*S*SS, 128*S*SS), 'layers of paper', font=f_sm, fill=255, anchor='lm')
# title block
kd.text((70*S*SS, 110*S*SS), spec['title'], font=f_t, fill=255, anchor='lm')
kd.text((70*S*SS, 182*S*SS), spec['subtitle'], font=f_it, fill=255, anchor='lm')
for i, line in enumerate(spec['foot']):
    kd.text((70*S*SS, (H-110*S+i*38*S)*SS), line, font=f_it, fill=255, anchor='lm')
# registration marks
for (mx, my) in ((W-70*S, 70*S), (W-70*S, H-70*S), (70*S, H-190*S)):
    kd.ellipse([(mx-16*S)*SS, (my-16*S)*SS, (mx+16*S)*SS, (my+16*S)*SS], outline=255, width=int(2*S*SS))
    kd.line([(mx-26*S)*SS, my*SS, (mx+26*S)*SS, my*SS], fill=255, width=int(2*S*SS)); kd.line([mx*SS, (my-26*S)*SS, mx*SS, (my+26*S)*SS], fill=255, width=int(2*S*SS))
keyp = np.asarray(key, np.float32)/255
# layers -> coverage: one pass of ink per layer
lay = ylw.copy()
ycov = 1-0.52**lay
rcov = np.where(lay > 2, 1-0.80**(lay-2), 0)
def down(a): return np.asarray(Image.fromarray((np.clip(a, 0, 1)*255).astype(np.uint8)).resize((W, H), Image.LANCZOS), np.float32)/255
ycov, rcov, keyp = down(ycov), down(rcov), down(keyp)
# drum 2 (red) is out of register by a hair; the key by less
rcov = ndi.shift(rcov, (2.4*S, -3.2*S), order=1); keyp = ndi.shift(keyp, (-1.0*S, 1.2*S), order=1)
rng = np.random.default_rng(3)
def grain(seed, amt, sig=0.7):
    n = np.random.default_rng(seed).standard_normal((H, W)).astype(np.float32)
    n = ndi.gaussian_filter(n, sig*S); n /= n.std()
    return np.clip(1 - amt*np.clip(n, -1.5, 3), 0, 1.15)
def band(seed):
    b = np.random.default_rng(seed).standard_normal(H//int(40*S)+3); b = np.interp(np.arange(H), np.arange(len(b))*40*S, b)
    return (1+0.035*ndi.gaussian_filter1d(b, 30*S))[:, None]
ycov = np.clip(ycov*grain(1, 0.16)*band(11), 0, 1); rcov = np.clip(rcov*grain(2, 0.20)*band(12), 0, 1); keyp = np.clip(keyp*grain(4, 0.10, 0.5), 0, 1)
paper = np.array([0.965, 0.945, 0.895])[None, None, :]*(1+0.018*ndi.gaussian_filter(rng.standard_normal((H, W)).astype(np.float32), (0.5*S, 3*S))[..., None]/0.2*0.2)
fl = ndi.gaussian_filter(rng.standard_normal((H, W)).astype(np.float32), 1.2*S); paper = paper*(1-0.05*(fl > 0.9*fl.max()*0.55)[..., None])
YEL = np.array([1.0, 0.86, 0.10]); RED = np.array([0.96, 0.24, 0.30]); BLU = np.array([0.13, 0.22, 0.52])
img = paper*(1-ycov[..., None]*(1-YEL))*(1-rcov[..., None]*(1-RED))*(1-keyp[..., None]*(1-BLU))
Image.fromarray((np.clip(img, 0, 1)*255).astype(np.uint8)).save(out); print('saved', out)
