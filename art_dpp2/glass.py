"""UNDER THE GLASS -- line engraving, six figures.   usage: glass.py W out.png [table.json]
Top row, the horn (tip at x = e^-e, height e): outlines k in K at natural size; outlines 16k magnified 16 across and 4 up;
outlines 256k magnified 256 across and 16 up.  The three figures agree: a ridge is 1/k wide and 1/sqrt(k) short of the tip,
so the paper still to come is ~ k^-3/2.
Bottom row, the shore (cliff at x = e^(1/e), height 1/e): outlines k in K; outlines 4k magnified 16 across; outlines 16k
magnified 256 across.  They agree too: the headland of sheet k reaches ~ 1/k^2 past the cliff, so the paper still to go is ~ k^-2."""
import sys, json, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
from towers import even_towers, limit_inv, X0, ETA, E
W = int(sys.argv[1]); OUT = sys.argv[2]; TAB = json.load(open(sys.argv[3])) if len(sys.argv) > 3 else None
S = W/2048.0; SS = 3; Q = W*SS; s = S*SS
def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r = gaussian_filter(r, sig, mode='wrap'); r -= r.mean(); return r/r.std()
ink = Image.new('L', (Q, Q), 0); red = Image.new('L', (Q, Q), 0); di = ImageDraw.Draw(ink); dr_ = ImageDraw.Draw(red)
lw = lambda v: max(int(round(v*s)), 1)
K1 = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 56, 64]
PW = int(545*s); GAP = int(56*s); OX = (Q-3*PW-2*GAP)//2; OY1 = int(290*s); OY2 = OY1+PW+int(158*s)
labels = []
def stroke(pts, w0, w1=None, layer=None):
    """polyline whose weight swells where the line faces the light from the upper left (burin pressure)"""
    layer = layer or di; pts = np.asarray(pts); n = len(pts)
    if w1 is None: layer.line([tuple(p) for p in pts], fill=255, width=lw(w0), joint='curve'); return
    d = np.gradient(pts, axis=0); L = np.hypot(d[:, 0], d[:, 1])+1e-9; nx, ny = -d[:, 1]/L, d[:, 0]/L       # normals
    lit = np.clip(-(nx*(-0.6)+ny*(-0.8)), 0, 1) if True else 0                       # facing lower right = in shade
    wd = (w0+(w1-w0)*lit)*s
    for i in range(0, n-1):
        w = max(int(round((wd[i]+wd[i+1])/2)), 1)
        layer.line([tuple(pts[i]), tuple(pts[i+1])], fill=255, width=w)
        if w > 2: r = w/2-0.5; layer.ellipse([pts[i][0]-r, pts[i][1]-r, pts[i][0]+r, pts[i][1]+r], fill=255)
def figure(col, row, lam, ks, fig, mag):
    px0 = OX+col*(PW+GAP); py0 = OY1 if row == 0 else OY2; PH = PW if row == 0 else int(0.76*PW)
    n = 2600
    if row == 0:      # horn: xi in [-0.066, 0.36], zeta in [-1.78, 0.10]
        xa, xb, ya, yb = -X0, 0.36, -1.78, 0.10
        xi = np.linspace(xa+1e-6/lam, xb, n); x = X0+xi/lam; vs = math.sqrt(lam)
        f = lambda v: (v-E)*vs
    else:             # shore: xi in [-0.4447, 0.86], y in [0, 1.06]
        xa, xb, ya, yb = 1.13-ETA, 0.80, -0.05, 0.81
        xi = np.linspace(xa, xb, n); x = ETA+xi/lam
        f = lambda v: v
    T = even_towers(x, ks); lim = limit_inv(x)
    X_ = lambda q: px0+(q-xa)/(xb-xa)*PW; Y_ = lambda z: py0+(yb-z)/(yb-ya)*PH
    # the body under the lowest outline: diagonal hatching, clipped
    low = np.minimum.reduce([T[k] for k in ks]+[lim]) if row == 0 else lim
    m = Image.new('L', (PW, PH), 0); dm = ImageDraw.Draw(m)
    poly = [(X_(a)-px0, np.clip(Y_(f(b))-py0, -5, PH+5)) for a, b in zip(xi, low)]+[(PW, PH+5), (0, PH+5)]
    dm.polygon(poly, fill=255)
    h = Image.new('L', (PW, PH), 0); dh = ImageDraw.Draw(h); st = int(7.5*s)
    for c in range(-PW, PW, st): dh.line([(c, PH), (c+PH, 0)], fill=255, width=lw(0.85))
    hb = Image.composite(h, Image.new('L', (PW, PH), 0), m); ink.paste(Image.fromarray(np.maximum(np.asarray(hb), np.asarray(ink.crop((px0, py0, px0+PW, py0+PH))))), (px0, py0))
    # outlines, clipped to the panel by drawing on a tile
    tile = Image.new('L', (PW, PH), 0); dt = ImageDraw.Draw(tile)
    def tl(v, w0, w1):
        pts = np.stack([X_(xi)-px0, np.clip(Y_(f(v))-py0, -40*s, PH+40*s)], 1)
        d = np.gradient(pts, axis=0); L = np.hypot(d[:, 0], d[:, 1])+1e-9; nx, ny = d[:, 1]/L, -d[:, 0]/L        # outward (up) normal
        lit = np.clip(nx*0.75+ny*0.2+0.15, 0, 1)                                                           # shade side: facing right
        wd = (w0+(w1-w0)*lit)*s
        for i in range(0, len(pts)-1, 1):
            w = max(int(round(wd[i])), 1); dt.line([tuple(pts[i]), tuple(pts[i+1])], fill=255, width=w)
            if w > 2: r = w/2-0.5; dt.ellipse([pts[i][0]-r, pts[i][1]-r, pts[i][0]+r, pts[i][1]+r], fill=255)
    for j, k in enumerate(ks):
        t = j/(len(ks)-1); tl(T[k], 1.5-0.75*t, 3.6-2.2*t)
    tl(lim, 1.7, 4.2)
    cur = np.asarray(ink.crop((px0, py0, px0+PW, py0+PH))); ink.paste(Image.fromarray(np.maximum(cur, np.asarray(tile))), (px0, py0))
    # frame
    g = int(9*s); di.rectangle([px0-g, py0-g, px0+PW+g, py0+PH+g], outline=255, width=lw(1.8)); g2 = g+int(6*s); di.rectangle([px0-g2, py0-g2, px0+PW+g2, py0+PH+g2], outline=255, width=lw(0.7))
    # the red: tip ring (horn) / hut at (1,1) or cliff foot (shore)
    if row == 0:
        cx, cy = X_(0.0), Y_(0.0); r = 9*s; dr_.ellipse([cx-r, cy-r, cx+r, cy+r], outline=255, width=lw(1.6))
    else:
        cx, cy = X_(0.0), Y_(1/E); r = 9*s; dr_.ellipse([cx-r, cy-r, cx+r, cy+r], outline=255, width=lw(1.6))
    labels.append((fig, mag, (px0-g2)/SS, (py0+PH+g2)/SS, (px0+PW+g2)/SS, ks, row, cx/SS))
figure(0, 0, 1, K1, 'Fig. 1', 'the horn, natural size')
figure(1, 0, 16, [16*k for k in K1], 'Fig. 2', '16 × across, 4 × up')
figure(2, 0, 256, [256*k for k in K1], 'Fig. 3', '256 × across, 16 × up')
K2 = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 28, 32]
figure(0, 1, 1, K2, 'Fig. 4', 'the shore, natural size')
figure(1, 1, 16, [4*k for k in K2], 'Fig. 5', '16 × across')
figure(2, 1, 256, [16*k for k in K2], 'Fig. 6', '256 × across')
# ---------------- print ----------------
paper = np.array([0.953, 0.930, 0.868], np.float32); indigo = np.array([0.105, 0.125, 0.270], np.float32); redc = np.array([0.80, 0.19, 0.15], np.float32)
I = np.asarray(ink.resize((W, W), Image.LANCZOS), np.float32)/255; Rr = np.asarray(red.resize((W, W), Image.LANCZOS), np.float32)/255
img = np.ones((W, W, 3), np.float32)*paper
img *= (1+0.018*noise((W, W), 0.9*S, 1)+0.014*noise((W, W), 60*S, 2))[..., None]
yy, xx = np.mgrid[0:W, 0:W].astype(np.float32); p1 = int(0.050*W); pt = p1; pb = W-p1
inside = (xx > p1) & (xx < W-p1) & (yy > pt) & (yy < pb); dpl = np.minimum(np.minimum(xx-p1, W-p1-xx), np.minimum(yy-pt, pb-yy))
img *= (1-0.035*inside)[..., None]
img *= (1-0.10*np.exp(-np.abs(dpl)/(2.0*S))*(dpl > 0)+0.05*np.exp(-np.abs(dpl)/(2.5*S))*(dpl <= 0))[..., None]
bite = 1+0.10*noise((W, W), 1.1*S, 5)
for lay, col in ((I, indigo), (Rr, redc)):
    a = np.clip(gaussian_filter(lay, 0.35*S)*bite*1.02, 0, 1)[..., None]; img = img*(1-a)+col*a
im = Image.fromarray((np.clip(img, 0, 1)*255+.5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz*S))
DJ = lambda sz: ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(sz*S))
pc = (46, 50, 92); rc = (196, 50, 40)
x0 = labels[0][2]
dr.text((x0, pt+int(60*S)), 'Under the Glass', font=F('Regular', 52), fill=pc)
dr.text((x0, pt+int(124*S)), 'The horn and the shore of the island, each at three magnifications. Every figure shows different sheets, and they are very nearly the same drawing.', font=F('Italic', 24.5), fill=pc)
for (fig, mag, xl, yb_, xr, ks, row, cx) in labels:
    dr.text((xl, yb_+int(12*S)), fig, font=F('Regular', 23), fill=pc); dr.text((xl+int(70*S), yb_+int(14*S)), mag, font=F('Italic', 21), fill=pc)
    dr.text((xr, yb_+int(16*S)), f'sheets {ks[0]:,} to {ks[-1]:,}', font=DJ(15.5), fill=pc, anchor='ra')
    if row == 1: pass
yb1 = labels[0][3]+int(56*S); yb2 = labels[3][3]+int(56*S)
T1 = ['The red ring is the tip of the horn, at x = e to the minus e and height e. Sheet 16k is to sheet k as a sixteenth across and a quarter up:',
      'a ridge is 1/k wide and 1/\u221ak short of the tip, so the paper still to come is as k to the minus three halves. (The glass only flattens the far slope.)']
T2 = ['The red ring is the lip of the cliff, at x = e to the 1/e and height 1/e. Sheet 4k is to sheet k as a sixteenth across and no lower:',
      'a headland is 1/k\u00b2 long, so the paper still to go is as k to the minus two. That is the smaller of the two, and so the island grows.']
for i, l in enumerate(T1): dr.text((x0, yb1+int(29*i*S)), l, font=F('Italic', 23), fill=pc)
for i, l in enumerate(T2): dr.text((x0, yb2+int(29*i*S)), l, font=F('Italic', 23), fill=pc)
if TAB:
    y0 = yb2+int(104*S); xl = x0; xr_ = labels[2][4]; lab = int(250*S); cw = (xr_-xl-lab)/(len(TAB['k'])+1)
    heads = ['sheet k', 'paper (the integral)', 'gained west of the hut', 'lost east of the hut', 'gained \u00d7 k to the 5/2', 'lost \u00d7 k\u00b3']
    dr.line([(xl, y0-int(8*S)), (xr_, y0-int(8*S))], fill=pc, width=max(int(1.6*S), 1))
    dr.line([(xl, y0+int(31*S)), (xr_, y0+int(31*S))], fill=pc, width=max(int(0.9*S), 1))
    dr.line([(xl, y0+int(31*6*S)+int(6*S)), (xr_, y0+int(31*6*S)+int(6*S))], fill=pc, width=max(int(1.6*S), 1))
    for r, hd in enumerate(heads):
        if r < 4: dr.text((xl, y0+int(31*r*S)), hd, font=F('Italic', 22), fill=pc)
        else: dr.text((xl, y0+int(31*r*S)+int(3*S)), hd, font=DJ(16), fill=rc if r == 4 else pc)
    rows = ['k', 'I', 'gain', 'loss', 'g52', 'l3']
    for j in range(len(TAB['k'])+1):
        xr = xl+lab+(j+1)*cw-int(4*S)
        for r, key in enumerate(rows):
            v = TAB[key][j] if j < len(TAB['k']) else TAB['lim'][r]
            dr.text((xr, y0+int(31*r*S)+int(3*S)), v, font=DJ(15.2), fill=rc if r == 4 else pc, anchor='ra')
    dr.text((xl, y0+int(31*6*S)+int(18*S)), TAB['foot'], font=DJ(13.6), fill=pc)
im.save(OUT); print('saved', OUT)
