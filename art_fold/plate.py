"""Six Wells -- a tin-glazed plate painted in cobalt (Delft manner).
The painting is a chart of EVERY first fold of the triangle.  Angle on the plate = direction the crease
faces; distance from the middle ring = how far the crease lies from the centre of the triangle.
Depth of blue = how small the silhouette can still be made by the best second fold (computed, math_folds/).
usage: python3 plate.py W out.png [lowres]"""
import sys, numpy as np, glob
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy import ndimage as ndi
from scipy.interpolate import RegularGridInterpolator
W = int(sys.argv[1]); out = sys.argv[2]; H = W; S = W/2048.0
low = len(sys.argv) > 3
if low:
    z = np.load('math_folds/landscape_61_177.npz'); G = z['G'][30:]; ths = np.degrees(z['ths'][30:]); ds = z['ds']
else:
    G = np.vstack([np.load('math_folds/G2_0_46.npy'), np.load('math_folds/G2_46_91.npy')]); ths = np.linspace(60, 90, 91); ds = np.linspace(-0.88, 0.88, 353)
valid = np.isfinite(G)
Gf = np.where(valid, G, 0.5)
itp = RegularGridInterpolator((ths, ds), Gf, bounds_error=False, fill_value=0.5)
itv = RegularGridInterpolator((ths, ds), valid.astype(float), bounds_error=False, fill_value=0.0)
def reduce(th, d):
    th = np.mod(th, 360.0); m = th >= 180; th = np.where(m, th-180, th); d = np.where(m, -d, d)
    th = np.mod(th, 120.0)
    m = th < 30; th = np.where(m, th+60, th); d = np.where(m, -d, d)
    th = np.where(th > 90, 180-th, th)
    m = th < 60; th = np.where(m, 120-th, th); d = np.where(m, -d, d)
    return th, d
def g_of(th, d):
    a, b = reduce(th, d); P = np.stack([a.ravel(), b.ravel()], 1)
    return itp(P).reshape(a.shape), itv(P).reshape(a.shape)
Y, X = np.mgrid[0:H, 0:W].astype(np.float32)
cx, cy = W/2, 965*S
r = np.hypot(X-cx, Y-cy); ang = np.degrees(np.arctan2(-(Y-cy), X-cx))
Rp = 900*S                 # plate radius
R0 = 0.58*Rp; kd = 0.30*Rp/0.88       # chart: radius = R0 + kd*d
def fbm(base, octs, seed, an=(1, 1)):
    rr = np.random.default_rng(seed); a = np.zeros((H, W), np.float32); amp = 1; tot = 0
    for o in range(octs):
        n = rr.standard_normal((H, W)).astype(np.float32); s = base/2**o*S
        q = ndi.gaussian_filter(n, (max(s*an[0], 0.3), max(s*an[1], 0.3))); a += amp*q/q.std(); tot += amp; amp *= 0.5
    return a/tot   # roughly unit variance
# ---------- the painting ----------
d = (r-R0)/kd
g, v = g_of(ang, d)
A2 = 2-np.sqrt(3)
depth = np.clip((0.5-g)/(0.5-A2), 0, 1)*np.clip(v*1.5-0.25, 0, 1)
# hand: the brush follows the rings and wavers
wob = fbm(60, 3, 5)*0.012
dq = depth + wob
nb = 9
lev = np.floor(dq*nb)/nb
frac = dq*nb - np.floor(dq*nb)
wash = lev + (1/nb)*np.clip((frac-0.0)/0.10, 0, 1)*0  # flat bands
# pigment pools at the upper edge of each band; a trek line where bands meet
pool = np.exp(-((1-frac)/0.16)**2)*0.10 + np.exp(-(frac/0.10)**2)*0.0
trek = np.exp(-(np.minimum(frac, 1-frac)*1.0/(nb*np.maximum(np.hypot(*np.gradient(dq)), 1e-5))/(1.1*S))**2)
streak = np.clip(1 + 0.10*fbm(2.0, 2, 6) + 0.10*fbm(18, 2, 7), 0.6, 1.5)
dens = (0.06 + 1.55*np.clip(wash, 0, 1)**1.25 + pool*(wash > 0.01))*streak
dens = dens*(depth > 0.004) + 0.0
dens += 0.9*trek*(lev > 0)*(v > 0.6)
# outline of the chart (where a crease would miss the paper): a firm blue line
edge = np.exp(-((v-0.5)/np.maximum(np.hypot(*np.gradient(v)), 1e-5)/(1.6*S))**2)*(np.hypot(*np.gradient(v)) > 1e-4)
dens += 1.6*edge
# rim ornament: two lines and a ring of 24 small leaves (one every 15 degrees: the directions a crease may face)
def ring(rr, w): return np.exp(-((r-rr)/(w*S))**2)
dens += 1.5*ring(0.965*Rp, 3.2) + 1.1*ring(0.945*Rp, 1.6) + 1.0*ring(0.235*Rp, 2.0) + 0.8*ring(0.25*Rp, 1.2)
a15 = np.mod(ang+7.5, 15)-7.5
leaf = np.exp(-((r-0.918*Rp)/(15*S))**4 - (np.radians(a15)*r/(6.0*S))**2)
a75 = np.mod(ang, 15)-7.5
leaf += 0.7*np.exp(-((r-0.918*Rp)/(4*S))**2 - (np.radians(a75)*r/(4.0*S))**2)
dens += 1.3*leaf
# middle of the plate: the triangle itself with its three axes, painted small
tr = 0.20*Rp
def sdtri(px, py, R):
    k = np.sqrt(3); px = np.abs(px)
    # equilateral triangle, apex up, circumradius R
    a = R*np.sqrt(3)/2; h = R*1.5
    d1 = py - R/2                      # below base
    d2 = (px*k/2 + (-py)*0.5) - R/2    # outside slanted side
    return np.maximum(d1, d2)
sd = sdtri(X-cx, Y-cy, tr)
dens += 1.4*np.exp(-(sd/(2.2*S))**2) + 0.22*(sd < 0)*streak
for a_ in (90, 210, 330):
    ux, uy = np.cos(np.radians(a_)), -np.sin(np.radians(a_))
    t = (X-cx)*ux + (Y-cy)*uy; n_ = -(X-cx)*uy + (Y-cy)*ux
    dens += 0.9*np.exp(-(n_/(1.5*S))**2)*(t < tr)*(t > -tr/2)
inplate = r < Rp
# ---------- glaze, body, light ----------
glaze = np.array([0.955, 0.955, 0.935])
absb = np.array([2.3, 1.55, 0.42])
soft = ndi.gaussian_filter(dens, 0.8*S)
col = glaze[None, None, :]*np.exp(-soft[..., None]*absb[None, None, :]*0.62)
# profile shading: well | cavetto | rim
prof = np.interp(r/Rp, [0, 0.84, 0.90, 0.985, 1.0], [0, 0.0, 0.022, 0.045, 0.034])
gy_, gx_ = np.gradient(ndi.gaussian_filter(prof*Rp, 2*S))
lx, ly = -0.55, -0.65
shade = 1 + 1.5*(gx_*lx + gy_*ly)
col = col*np.clip(shade, 0.6, 1.25)[..., None]
# crackle: fine network in the glaze
from scipy.spatial import cKDTree
rs = np.random.default_rng(21); npts = 2600
pts = np.stack([cx+Rp*np.sqrt(rs.uniform(0, 1.05, npts))*np.cos(rs.uniform(0, 2*np.pi, npts)), cy+Rp*np.sqrt(rs.uniform(0, 1.05, npts))*np.sin(rs.uniform(0, 2*np.pi, npts))], 1)
jit = np.stack([X.ravel()+3*S*fbm(12, 2, 23).ravel(), Y.ravel()+3*S*fbm(12, 2, 24).ravel()], 1)
dd2, _ = cKDTree(pts).query(jit, k=2)
cnet = np.exp(-((dd2[:, 1]-dd2[:, 0])/(1.1*S))**2).reshape(H, W).astype(np.float32)
col = col*(1-0.085*cnet[..., None]*np.array([1.0, 0.9, 0.7]))
# gloss: a window reflected in the glaze
wxr, wyr = cx-0.36*Rp, cy-0.40*Rp
refl = np.exp(-(((X-wxr)/(0.20*Rp))**4 + ((Y-wyr)/(0.13*Rp))**4))*0.20
refl *= 1-0.6*np.exp(-((X-wxr)/(0.012*Rp))**2)        # the mullion
rimspec = np.exp(-((r-0.975*Rp)/(6*S))**2)*np.clip(-(X-cx)/r*0.6-(Y-cy)/r*0.7, 0, 1)**2*0.75
col = col + (refl+rimspec)[..., None]
# ---------- the cloth and the shadow ----------
weave = 0.5+0.5*np.sin(2*np.pi*X/(3.4*S))*np.sin(2*np.pi*Y/(3.4*S))
cloth = np.array([0.085, 0.12, 0.26])[None, None, :]*(0.85+0.25*weave[..., None]+0.08*fbm(200, 3, 31)[..., None])
sh = np.exp(-np.maximum(np.hypot(X-cx-26*S, Y-cy-34*S)-Rp, 0)/(38*S))
sh = np.where(np.hypot(X-cx-26*S, Y-cy-34*S) < Rp, 1, sh)
cloth = cloth*(1-0.72*sh[..., None])
aa = np.clip((Rp-r)/1.5+0.5, 0, 1)[..., None]
img = cloth*(1-aa) + col*aa
# six red enamel dots: the three symmetry axes, each seen from both sides
im = Image.fromarray((np.clip(img, 0, 1)*255).astype(np.uint8)).convert('RGBA')
ov = Image.new('RGBA', (W*2, H*2), (0, 0, 0, 0)); dr = ImageDraw.Draw(ov)
for a_ in range(0, 360, 60):
    px, py = (cx+R0*np.cos(np.radians(a_)))*2, (cy-R0*np.sin(np.radians(a_)))*2; q = 7.5*S*2
    dr.ellipse([px-q, py-q, px+q, py+q], fill=(196, 44, 36, 255))
    dr.ellipse([px-q*0.55, py-q*0.6, px-q*0.05, py-q*0.1], fill=(240, 130, 110, 255))
im = Image.alpha_composite(im, ov.resize((W, H), Image.LANCZOS)).convert('RGB')
dr = ImageDraw.Draw(im)
f1 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(46*S))
f2 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(27*S))
dr.text((W/2, H-128*S), 'Six Wells', font=f1, fill=(236, 232, 220), anchor='mm')
dr.text((W/2, H-78*S), 'every first fold of the triangle: round the plate, the way the crease faces; out from the middle ring, how far it lies from the centre.',
        font=f2, fill=(170, 186, 222), anchor='mm')
dr.text((W/2, H-42*S), 'The deeper the blue, the smaller the best second fold can leave it.  The red dots are the three axes, met twice: 2 − √3, and nowhere else.',
        font=f2, fill=(170, 186, 222), anchor='mm')
im.save(out); print('saved', out)
