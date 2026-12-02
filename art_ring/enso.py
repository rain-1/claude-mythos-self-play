"""Six Circles and the Point They Leave — sumi ink on paper.
Why a flat sheet cannot be filled with circles: every circle's centre must lie on another circle,
which then lies inside the first and is less than half its size; follow the centres down and they
close on a single point that no circle can pass through.
usage: python3 enso.py SIZE out.png"""
import sys, math, numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from PIL import Image, ImageDraw, ImageFont

S = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
OUT = sys.argv[2] if len(sys.argv) > 2 else 'enso_proof.png'
rng = np.random.default_rng(7)
k = S/2048.0

def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32)
    n = gaussian_filter(r, sig, mode='wrap'); return n/n.std()

# ---- the circles: C_{n+1} passes through the centre of C_n and lies inside it
cs = [np.array([0.50, 0.455])]; rs = [0.365]
ratio = [0.49]*40
ang = math.radians(205.0)
for q in ratio:
    r = rs[-1]*q
    cs.append(cs[-1] + r*np.array([math.cos(ang), math.sin(ang)]))   # centre at distance r from old centre
    rs.append(r)
    ang += math.radians(137.5*0.55)
# the limit point
lim = cs[-1].copy()
print('limit point', lim, 'radii', np.round(rs, 5))

yy, xx = np.mgrid[0:S, 0:S].astype(np.float32)
X = (xx + 0.5)/S; Y = (yy + 0.5)/S
dens = np.zeros((S, S), np.float32)      # ink optical density
wet = np.zeros((S, S), np.float32)

NVIS = 6
for n in range(NVIS):
    c = cs[n]; r = rs[n]
    dx = X - c[0]; dy = Y - c[1]
    rad = np.hypot(dx, dy)
    a0 = math.radians(100 + 73*n)                    # where the brush lands
    s = np.mod((np.arctan2(dy, dx) - a0)/(2*np.pi), 1.0)   # 0..1 along the stroke (clockwise on screen)
    # brush half-width along the stroke: lands heavy, thins, lifts with a flick
    wmax = (0.060*r + 0.0011)*(1.0 if n < 6 else 1.25)
    width = wmax*(0.72 + 0.38*np.exp(-(s/0.10)**2) + 0.10*np.sin(2*np.pi*(s*1.3 + 0.2*n)) - 0.16*s**3)
    # wobble of the hand
    wob = 0.012*r*np.sin(2*np.pi*s*2 + n) + 0.006*r*np.sin(2*np.pi*s*5 + 2.1*n)
    w = (rad - r - wob)/width                         # -1..1 across the brush
    # edge roughness
    en = noise((S, S), 5.0*k + 0.4, 100 + n)*0.07 + noise((S, S), 1.4*k + 0.3, 200 + n)*0.025
    inside = np.clip((1.0 - np.abs(w) + en)/0.07, 0, 1)
    # bristles: 1-D noise across the brush, stretched along the stroke
    nb = 220
    bw = np.random.default_rng(300 + n).random(nb).astype(np.float32)
    bw = gaussian_filter(bw, 1.2, mode='wrap'); bw = (bw - bw.min())/(bw.max() - bw.min())
    bi = np.clip((w*0.5 + 0.5), 0, 1)*(nb - 1)
    # bristles drift slowly across as the stroke goes
    drift = 6.0*np.sin(2*np.pi*s*1.5 + n)
    b = np.interp((bi + drift) % (nb - 1), np.arange(nb), bw).astype(np.float32)
    b += 0.10*noise((S, S), 1.0*k + 0.3, 400 + n)
    dry = np.clip((s - 0.40)/0.60, 0, 1)**1.25*0.80 - 0.06       # ink runs out
    streak = np.clip((b - dry)/0.10, 0, 1)
    streak = np.where(s < 0.40, 1.0, streak)
    # the stroke overlaps its own beginning: the dry end rides over the wet start
    load = 1.60 - 1.15*s**0.8
    edge = 1 + 0.35*np.clip((np.abs(w) - 0.72)/0.28, 0, 1)*(1 - s)      # wet rim
    d = inside*streak*load*edge
    # the landing blob
    lx = c[0] + r*math.cos(a0); ly = c[1] + r*math.sin(a0)
    blob = np.exp(-(((X - lx)**2 + (Y - ly)**2)/(1.15*wmax)**2)**1.6)*1.5
    d = np.maximum(d, blob*np.clip(1 + en*3, 0, 1.3))
    tone = [1.0, 0.86, 0.95, 0.80, 0.92, 0.85, 0.95, 0.9, 1.0][n]
    dens = dens + d*tone - 0.25*dens*np.clip(d, 0, 1)*0     # ink over ink adds
    wet = np.maximum(wet, inside*(1 - s)*tone)

# bleed into the paper: a soft halo where the brush was wettest, and fibre wicking
halo = gaussian_filter(wet, 7*k)*0.9
fib = noise((S, S), (0.6*k + 0.2, 9*k), 11)*0.5 + noise((S, S), (9*k, 0.6*k + 0.2), 12)*0.5
dens_b = 0.80*dens + 0.20*gaussian_filter(dens, 1.6*k)
dens_b += 0.16*np.clip(halo - 0.35*wet, 0, 1)*(1 + 0.6*fib)
# pooling: darker where the wet ink settled, granulation
gran = 1 + 0.10*noise((S, S), 1.2*k + 0.3, 13) + 0.08*noise((S, S), 6*k, 14)
dens_b *= gran

# ---- paper
paper = np.ones((S, S, 3), np.float32)*np.array([0.957, 0.936, 0.885], np.float32)
cloud = noise((S, S), 140*k, 1)*0.010 + noise((S, S), 30*k, 2)*0.004
paper *= (1 + cloud + 0.010*fib)[..., None]
# long fibres
fl = np.zeros((S, S), np.float32)
pil = Image.new('L', (S, S), 0); drw = ImageDraw.Draw(pil)
for i in range(520):
    x0 = rng.uniform(0, S); y0 = rng.uniform(0, S); L = rng.uniform(30, 150)*k; a = rng.uniform(0, np.pi)
    bend = rng.uniform(-0.6, 0.6)
    pts = [(x0 + t*L*math.cos(a + bend*t), y0 + t*L*math.sin(a + bend*t)) for t in np.linspace(0, 1, 8)]
    drw.line(pts, fill=int(rng.uniform(60, 170)), width=max(1, int(round(1.3*k))))
fl = gaussian_filter(np.asarray(pil, np.float32)/255, 0.7*k + 0.2)
paper *= (1 - 0.050*fl)[..., None]
paper[..., 2] *= (1 - 0.030*fl)

ink = np.array([1.9, 1.95, 1.75], np.float32)       # warm-black sumi: absorbs a touch less blue (bluish grey washes)
img = paper*np.exp(-dens_b[..., None]*ink*1.45)

# ---- the red point (a cinnabar seal dot) at the limit
px, py = lim
rd = np.hypot(X - px, Y - py)
rr = 0.0042
m = np.clip((rr*(1 + 0.10*noise((S, S), 2.5*k + 0.3, 21)) - rd)/(1.2/S), 0, 1)
m *= np.clip(0.80 + 0.25*noise((S, S), 0.9*k + 0.3, 22), 0, 1)
red = np.array([0.80, 0.13, 0.09], np.float32)
img = img*(1 - m[..., None]) + (img*0.25 + 0.75*red)*m[..., None]

# ---- captions
def font(name, size):
    for p in ['/usr/share/fonts/truetype/liberation/' + name, '/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf']:
        try: return ImageFont.truetype(p, size)
        except Exception: pass
out = Image.fromarray((np.clip(img, 0, 1)**(1/1.0)*255 + 0.5).astype(np.uint8))
lay = Image.new('L', (S, S), 0); d = ImageDraw.Draw(lay)
f1 = font('LiberationSerif-Regular.ttf', int(46*k)); f2 = font('LiberationSerif-Italic.ttf', int(31*k)); f3 = font('LiberationSerif-Regular.ttf', int(24*k))
d.text((S*0.5, S*0.895), 'SIX CIRCLES AND THE POINT THEY LEAVE', font=f1, fill=235, anchor='mm')
d.text((S*0.5, S*0.930), 'Each circle is drawn through the centre of the one before, so it is less than half as wide.', font=f2, fill=215, anchor='mm')
d.text((S*0.5, S*0.955), 'The centres close on one point. No circle can pass through it: that is why a flat sheet cannot be filled with circles.', font=f2, fill=215, anchor='mm')
d.text((S*0.5, S*0.981), 'radii 1, 0.49, 0.24, 0.118, 0.058, 0.028, and so on for ever   ·   sumi on paper, one cinnabar dot', font=f3, fill=170, anchor='mm')
a = np.asarray(lay, np.float32)/255
arr = np.asarray(out, np.float32)/255
arr = arr*(1 - 0.88*a[..., None]) + np.array([0.10, 0.10, 0.12])*0.88*a[..., None]
Image.fromarray((np.clip(arr, 0, 1)*255 + 0.5).astype(np.uint8)).save(OUT)
