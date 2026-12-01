"""The Sixth Pane -- window stars of tissue paper (backlit transparency).
Every star is made of 6*2^n equilateral triangles of ONE yellow tissue, each folded n times on itself
at one corner (the bisector fan).  Colour is nothing but the layer count: T = t1^layers.
usage: python3 window.py W out.png"""
import sys, numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy import ndimage as ndi
W = int(sys.argv[1]); out = sys.argv[2]; H = W; S = W/4096.0
rng = np.random.default_rng(7)
def sm(a, b, x): t = np.clip((x-a)/(b-a), 0, 1); return t*t*(3-2*t)
def fbm(shape, base, octs=5, seed=0, gain=0.5):
    r = np.random.default_rng(seed); a = np.zeros(shape, np.float32); amp = 1.0; tot = 0
    for o in range(octs):
        sc = max(1, int(base/2**o))
        n = r.standard_normal((shape[0]//sc+3, shape[1]//sc+3)).astype(np.float32)
        n = ndi.zoom(n, sc, order=1)[:shape[0], :shape[1]]
        a += amp*n; tot += amp; amp *= gain
    return a/tot
Y, X = np.mgrid[0:H, 0:W].astype(np.float32)
# ---------------- layout ----------------
wx0, wx1, wy0, wy1 = 300*S, 3796*S, 220*S, 3120*S      # glass opening (outer edge of glass)
mull = 52*S
ncol, nrow = 3, 2
pw = (wx1-wx0-(ncol-1)*mull)/ncol; ph = (wy1-wy0-(nrow-1)*mull)/nrow
panes = [(wx0+c*(pw+mull), wy0+r*(ph+mull)) for r in range(nrow) for c in range(ncol)]
Rs = 0.455*pw                                           # triangle side = circumradius of every star
centres = [(px+pw/2, py+ph/2) for px, py in panes]
sun = centres[5]
# ---------------- outside: a winter morning ----------------
hor = 2700*S
import os
VAR = os.environ.get('VAR', 'b')
if VAR == 'a': sky_top = np.array([0.60, 0.72, 0.90]); sky_mid = np.array([0.86, 0.86, 0.93]); sky_low = np.array([1.00, 0.86, 0.70])
if VAR == 'b': sky_top = np.array([0.40, 0.54, 0.86]); sky_mid = np.array([0.78, 0.74, 0.92]); sky_low = np.array([1.00, 0.80, 0.66])
if VAR == 'c': sky_top = np.array([0.50, 0.66, 0.90]); sky_mid = np.array([0.92, 0.80, 0.86]); sky_low = np.array([1.00, 0.84, 0.62])
t = np.clip((Y-wy0)/(hor-wy0), 0, 1)[..., None]
bg = np.where(t < 0.55, sky_top + (sky_mid-sky_top)*(t/0.55), sky_mid + (sky_low-sky_mid)*((t-0.55)/0.45)).astype(np.float32)
ds = np.hypot(X-sun[0], Y-sun[1])
glow = np.exp(-ds/(1500*S))[..., None]
bg = bg*(1-0.10*glow) + glow*np.array([0.16, 0.06, -0.06])
# thin high cloud streaks
cl = fbm((H, W), 420*S, 5, 3); cl = ndi.gaussian_filter(cl, (6*S, 60*S))
clm = sm(0.02, 0.22, cl)*sm(hor, hor-1700*S, Y)*0.55
bg = bg*(1-clm[..., None]) + clm[..., None]*np.array([1.0, 0.93, 0.88])
# sun disc: radius exactly Rs (the limit of the stars)
disc = sm(Rs+3*S, Rs-3*S, ds)
bg = bg*(1-disc[..., None]) + disc[..., None]*np.array([1.0, 0.975, 0.86])*1.06
# far hills (two ranges) and the snow field
def ridge(seed, y0, amp, base):
    r = np.random.default_rng(seed); n = r.standard_normal(W//max(1, int(base))+4)
    f = np.interp(np.arange(W), np.arange(len(n))*base, n)
    f = ndi.gaussian_filter1d(f, base*0.6)
    return y0 + amp*f/np.abs(f).max()
r1 = ridge(11, hor-150*S, 70*S, 300*S); r2 = ridge(12, hor-40*S, 50*S, 500*S)
m1 = sm(-2*S, 2*S, Y-r1[None, :]); m2 = sm(-2*S, 2*S, Y-r2[None, :])
hill1 = np.array([0.72, 0.76, 0.91]) + glow*np.array([0.16, 0.04, -0.06])
hill2 = np.array([0.62, 0.68, 0.88]) + glow*np.array([0.20, 0.06, -0.04])
bg = bg*(1-m1[..., None]) + m1[..., None]*hill1
bg = bg*(1-m2[..., None]) + m2[..., None]*hill2
snow_n = fbm((H, W), 300*S, 5, 5); snow_n = ndi.gaussian_filter(snow_n, (4*S, 40*S))
gy = np.clip((Y-hor)/(wy1-hor), 0, 1)
snow = (np.array([0.93, 0.93, 0.98])[None, None, :]*(1-0.10*gy[..., None]) + snow_n[..., None]*np.array([0.10, 0.07, 0.03])
        + glow*np.array([0.06, 0.02, -0.06]))
ms = sm(-2*S, 2*S, Y-(hor+20*S+30*S*np.sin(X/(700*S))))
bg = bg*(1-ms[..., None]) + ms[..., None]*snow
# path of sunlight on the snow under the sun
pathm = np.exp(-((X-sun[0])/(260*S+0.9*np.maximum(Y-hor, 0)))**2)*ms*0.5
bg = bg + pathm[..., None]*np.array([0.14, 0.10, 0.0])
# bare trees (dark blue-violet, far ones paler) with long blue shadows toward us
timg = Image.new('L', (W, H), 0); td = ImageDraw.Draw(timg)
shimg = Image.new('L', (W, H), 0); sd = ImageDraw.Draw(shimg)
def tree(x, y, L, ang, w, depth):
    if depth == 0 or L < 3*S: return
    x2 = x + L*np.sin(ang); y2 = y - L*np.cos(ang)
    td.line([x, y, x2, y2], fill=255, width=max(1, int(round(w))))
    k = 2 if rng.random() < 0.75 else 3
    for i in range(k):
        tree(x2, y2, L*rng.uniform(0.62, 0.80), ang + rng.uniform(-0.65, 0.65), w*0.68, depth-1)
trees = [(560, 2880, 620, 34), (1080, 2790, 360, 20), (1760, 2930, 760, 40), (2440, 2770, 280, 15), (190, 2780, 320, 18), (3600, 2800, 330, 17), (1380, 2760, 210, 11), (2080, 2750, 180, 10)]
for (tx, ty, L, w) in trees:
    tx *= S; ty *= S; L *= S; w *= S
    tree(tx, ty, L, rng.uniform(-0.06, 0.06), w, 9)
    # shadow: away from the sun, flattened
    dx = tx-sun[0]; k = 1.6
    sd.polygon([(tx-w*0.6, ty), (tx+w*0.6, ty), (tx+dx*0.5+w*3, ty+L*k), (tx+dx*0.5-w*3, ty+L*k)], fill=255)
tm = np.asarray(timg.filter(ImageFilter.GaussianBlur(1.2*S)), np.float32)/255
shm = np.asarray(shimg.filter(ImageFilter.GaussianBlur(14*S)), np.float32)/255*ms
bg = bg*(1-0.28*shm[..., None]*np.array([1.0, 0.8, 0.45]))
tcol = np.array([0.30, 0.30, 0.46]) + glow*np.array([0.30, 0.10, 0.0])
bg = bg*(1-0.9*tm[..., None]) + 0.9*tm[..., None]*tcol
bg = np.clip(bg, 0, 1.3).astype(np.float32)
# depth of field: the eye is on the glass
bgb = np.stack([ndi.gaussian_filter(bg[..., c], 7*S) for c in range(3)], -1)
bgd = np.stack([ndi.gaussian_filter(bg[..., c], 60*S) for c in range(3)], -1)   # what paper sees
img = bgb.copy()
# a few flakes still coming down, out of focus
fl_ = Image.new('L', (W, H), 0); fd_ = ImageDraw.Draw(fl_); r_ = np.random.default_rng(77)
for _ in range(420):
    fx, fy = r_.uniform(wx0, wx1), r_.uniform(wy0, wy1); fr_ = r_.uniform(2.5, 8.5)*S
    fd_.ellipse([fx-fr_, fy-fr_, fx+fr_, fy+fr_], fill=int(r_.uniform(90, 215)))
flk = np.asarray(fl_.filter(ImageFilter.GaussianBlur(2.2*S)), np.float32)/255
img = img*(1-0.8*flk[..., None]) + 0.8*flk[..., None]*np.array([1.0, 0.99, 0.98])
# ---------------- frost at the corners of each pane ----------------
fr_n = fbm((H, W), 300*S, 5, 21, 0.5); fr_n = ndi.gaussian_filter(fr_n, 6*S)
f1n = fbm((H, W), 34*S, 4, 22, 0.6); ridg = 1-np.abs(f1n)/np.abs(f1n).max()*2.2; ridg = np.clip(ridg, 0, 1)**3
frost = np.zeros((H, W), np.float32)
for (px, py) in panes:
    dxl = X-px; dxr = px+pw-X; dyt = Y-py; dyb = py+ph-Y
    inside = (dxl > 0) & (dxr > 0) & (dyt > 0) & (dyb > 0)
    e = np.minimum(np.minimum(dxl, dxr), np.minimum(dyt*1.6, dyb*0.7))
    corner = np.hypot(np.minimum(dxl, dxr), np.minimum(dyt, dyb))
    lvl = np.minimum(e*2.4, corner) + 300*S*fr_n
    f = sm(300*S, 40*S, lvl)
    frost = np.where(inside, np.maximum(frost, f), frost)
frost = np.clip(frost*(0.45+0.75*ridg), 0, 0.9)
fcol = bgd*0.45 + 0.55*np.array([0.93, 0.96, 1.0])
img = img*(1-frost[..., None]) + frost[..., None]*fcol
# ---------------- the stars ----------------
t1 = np.array([0.992, 0.940, 0.640])            # one layer of the yellow tissue
lnt = np.log(t1)
fib = 1 + 0.035*fbm((H, W), 6*S, 3, 31) + 0.03*ndi.gaussian_filter(np.random.default_rng(32).standard_normal((H, W)).astype(np.float32), (0.6*S, 9*S))
def star_layers(n, c, rot):
    eps = np.pi/3/2**n; h = np.sqrt(3)/2*Rs
    x0, x1 = int(c[0]-Rs-4), int(c[0]+Rs+5); y0, y1 = int(c[1]-Rs-4), int(c[1]+Rs+5)
    xx = X[y0:y1, x0:x1]-c[0]; yy = Y[y0:y1, x0:x1]-c[1]
    r = np.hypot(xx, yy); psi = np.mod(np.arctan2(yy, xx)-rot, 2*eps)
    u = np.where(psi < eps, psi, 2*eps-psi)
    rr = lambda phi: h/np.cos(phi-np.pi/6)
    cnt = np.zeros_like(r); edge = np.zeros_like(r)
    for j in range(2**n):
        a, b = rr(j*eps), rr((j+1)*eps)
        p, q = (a, b) if j % 2 == 0 else (b, a)
        Rj = p*q*np.sin(eps)/(p*np.sin(u)+q*np.sin(eps-u))
        cov = np.clip((Rj-r)/1.2+0.5, 0, 1)
        cnt += cov; edge += np.exp(-((Rj-r)/(1.3*max(S, 0.5)))**2)
    # creases between neighbouring blades (rays) -- faint
    ray = np.exp(-(np.minimum(u, eps-u)*r/(1.0*max(S, 0.5)))**2)*(cnt > 0.5)
    return (y0, y1, x0, x1), cnt, edge, ray
stars = [(1, centres[0], np.pi/2), (2, centres[1], np.pi/2), (3, centres[2], np.pi/2), (4, centres[3], np.pi/2), (5, centres[4], np.pi/2)]
for n, c, rot in stars:
    (y0, y1, x0, x1), cnt, edge, ray = star_layers(n, c, rot)
    T = np.exp(cnt[..., None]*lnt[None, None, :])
    paper = np.clip(cnt, 0, 1)[..., None]
    back = bgd[y0:y1, x0:x1]*0.30 + 0.12*img[y0:y1, x0:x1] + 0.58*np.array([1.04, 1.02, 0.97])            # tissue diffuses what is behind it
    lit = back*T*fib[y0:y1, x0:x1, None]
    lit *= (1-0.10*np.clip(edge, 0, 1)[..., None]*np.clip(cnt, 0, 1)[..., None])     # paper edges
    lit *= (1-0.05*ray[..., None])
    img[y0:y1, x0:x1] = img[y0:y1, x0:x1]*(1-paper) + lit*paper
# ---------------- the room: frame, wall, sill (contre-jour) ----------------
wall = np.array([0.105, 0.115, 0.21]); 
wn = fbm((H, W), 500*S, 4, 41)
wallc = wall[None, None, :]*(1+0.25*wn[..., None]) + 0.06*np.exp(-np.hypot(X-W/2, Y-H*0.45)/(2600*S))[..., None]
framec = np.array([0.30, 0.29, 0.40])
fw = 120*S
in_open = (X > wx0) & (X < wx1) & (Y > wy0) & (Y < wy1)
in_frame = (X > wx0-fw) & (X < wx1+fw) & (Y > wy0-fw) & (Y < wy1+fw*0.5)
in_pane = np.zeros((H, W), bool); dpane = np.full((H, W), 1e9, np.float32)
for (px, py) in panes:
    ip = (X > px) & (X < px+pw) & (Y > py) & (Y < py+ph); in_pane |= ip
    d = np.maximum(np.maximum(px-X, X-(px+pw)), np.maximum(py-Y, Y-(py+ph)))
    dpane = np.minimum(dpane, d)
room = np.broadcast_to(wallc, (H, W, 3)).copy()
fr = framec[None, None, :]*(1+0.06*fbm((H, W), 40*S, 3, 43)[..., None])
# bevel: frame/mullion edges next to the glass catch the light
rim = np.exp(-(dpane/(7*S))**2)*(dpane > 0)
fr = fr + rim[..., None]*np.array([0.55, 0.50, 0.45])
fr = fr*(1-0.25*sm(0, 26*S, dpane)[..., None]*sm(60*S, 26*S, dpane)[..., None])
room = np.where(in_frame[..., None], fr, room)
# sill: a board in front, lit from above-behind
sy0, sy1 = wy1+fw*0.5, wy1+fw*0.5+420*S
sill = (Y >= sy0) & (Y < sy1) & (X > wx0-fw-60*S) & (X < wx1+fw+60*S)
wood = np.array([0.50, 0.40, 0.36])*(1+0.10*ndi.gaussian_filter(np.random.default_rng(44).standard_normal((H, W)).astype(np.float32), (1.2*S, 80*S))[..., None]*3)
lightfall = sm(sy1, sy0, Y)[..., None]
woodc = wood*(0.55+0.75*lightfall)
# light through the panes falls on the sill: warm bars between mullion shadows, tinted under the stars
bar = np.zeros((H, W, 3), np.float32)
for i, (px, py) in enumerate(panes[3:]):
    shear = (Y-sy0)*(-0.55)
    m = sm(px-6*S, px+10*S, X-shear)*sm(px+pw+6*S, px+pw-10*S, X-shear)
    tint = np.array([1.0, 0.93, 0.80])
    bar += m[..., None]*tint
    if i < 2:
        n, c, rot = stars[3+i]
        dd = np.hypot((X-shear-c[0]), (Y-sy0-170*S)*2.9)
        k = sm(Rs*1.0, Rs*0.80, dd)
        bar += -m[..., None]*k[..., None]*(1-np.array([1.0, 0.62, 0.12]))*0.85
woodc = woodc*(0.62+0.75*bar)
room = np.where(sill[..., None], woodc, room)
# front edge of the sill
edge_s = (Y >= sy1) & (Y < sy1+46*S) & (X > wx0-fw-60*S) & (X < wx1+fw+60*S)
room = np.where(edge_s[..., None], wood*0.30, room)
below = (Y >= sy1+46*S)
room = np.where(below[..., None], wallc*0.9, room)
vis = in_pane
final = np.where(vis[..., None], img, room)
# soft bloom from the glass into the room
lum = np.where(vis[..., None], np.clip(img, 0, 1.3), 0)
bloom = np.stack([ndi.gaussian_filter(lum[..., c], 70*S) for c in range(3)], -1)
final = final + 0.10*bloom*(~vis)[..., None] + 0.03*bloom
np.save('/tmp/claude-0/-home-user-claude-mythos-self-play/c7a5ef85-dbea-55bf-9328-4882382bec61/scratchpad/final_%d.npy' % W, final.astype(np.float32)) if False else None
# ---------------- things on the sill ----------------
im = Image.fromarray((np.clip(final, 0, 1)**(1/1.0)*255).astype(np.uint8)).convert('RGB')
ov = Image.new('RGBA', (W, H), (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
def P(x, y): return (x*S, y*S)
# an unfolded triangle with its seven creases (n = 3), lying on the sill in perspective
def sillpt(u, v, x0, y0, sc):     # u right, v away from us
    return (x0 + (u - 0.50*v)*sc)*S, (y0 - 0.46*v*sc)*S
x0, y0, sc = 760, 3545, 620
A = (0.0, 0.0); B = (1.0, 0.0); C = (0.5, np.sqrt(3)/2)
d.polygon([sillpt(*A, x0+10, y0+8, sc), sillpt(*B, x0+10, y0+8, sc), sillpt(*C, x0+10, y0+8, sc)], fill=(40, 28, 30, 110))
# eight facets, alternately tilted toward and away from the window light
edge_pts = [(1.0, 0.0)]
for j in range(1, 8):
    ph_ = j*np.pi/3/8; rr_ = (np.sqrt(3)/2)/np.cos(ph_-np.pi/6); edge_pts.append((rr_*np.cos(ph_), rr_*np.sin(ph_)))
edge_pts.append(C)
kinds = [0, 1, 1, 0, 0, 0, 1, 1]      # paper-folding sequence V V M V V M M -> facet tilt flips at each crease
tilt = 1
for j in range(8):
    fillc = (253, 238, 164, 246) if tilt > 0 else (236, 212, 122, 246)
    d.polygon([sillpt(*A, x0, y0, sc), sillpt(*edge_pts[j], x0, y0, sc), sillpt(*edge_pts[j+1], x0, y0, sc)], fill=fillc)
    tilt = -tilt
for j in range(1, 8):
    d.line([sillpt(*A, x0, y0, sc), sillpt(*edge_pts[j], x0, y0, sc)], fill=(188, 146, 70, 255), width=max(1, int(2*S)))
# a small stack of fresh triangles
for k in range(7):
    xo, yo = 1790 + 12*np.sin(k*2.1), 3540 - 9*k
    d.polygon([sillpt(*A, xo, yo, 520), sillpt(*B, xo, yo, 520), sillpt(*C, xo, yo, 520)], fill=(252-3*k, 228-5*k, 132-9*k, 255), outline=(170, 120, 50, 255))
# one twice-folded triangle left on the sill: four layers deep at the corner, two at the tip
xo, yo, sc2 = 2470, 3545, 640
Dp = (0.8966*np.cos(np.pi/12), 0.8966*np.sin(np.pi/12)); Hp = (np.sqrt(3)/2, 0.0)
d.polygon([sillpt(0, 0, xo+10, yo+8, sc2), sillpt(1, 0, xo+10, yo+8, sc2), sillpt(*Dp, xo+10, yo+8, sc2)], fill=(40, 28, 30, 110))
d.polygon([sillpt(0, 0, xo, yo, sc2), sillpt(1, 0, xo, yo, sc2), sillpt(*Dp, xo, yo, sc2)], fill=(250, 214, 96, 255))
d.polygon([sillpt(0, 0, xo, yo, sc2), sillpt(*Hp, xo, yo, sc2), sillpt(*Dp, xo, yo, sc2)], fill=(244, 180, 40, 255))
d.line([sillpt(0, 0, xo, yo, sc2), sillpt(1, 0, xo, yo, sc2), sillpt(*Dp, xo, yo, sc2), sillpt(0, 0, xo, yo, sc2)], fill=(170, 110, 40, 255), width=max(1, int(3*S)))
im = Image.alpha_composite(im.convert('RGBA'), ov).convert('RGB')
# ---------------- the cat, looking at the sixth pane ----------------
cs = 2; cm = Image.new('L', (W*cs, H*cs), 0); cd = ImageDraw.Draw(cm)
cx, cyb = 3400*S*cs, (sy0/S+250)*S*cs; u_ = S*cs
cd.ellipse([cx-150*u_, cyb-400*u_, cx+150*u_, cyb+30*u_], fill=255)             # body
cd.ellipse([cx-178*u_, cyb-225*u_, cx+178*u_, cyb+22*u_], fill=255)             # haunches
cd.ellipse([cx-92*u_, cyb-545*u_, cx+92*u_, cyb-375*u_], fill=255)              # head
cd.polygon([(cx-88*u_, cyb-490*u_), (cx-74*u_, cyb-610*u_), (cx-18*u_, cyb-530*u_)], fill=255)
cd.polygon([(cx+88*u_, cyb-490*u_), (cx+74*u_, cyb-610*u_), (cx+18*u_, cyb-530*u_)], fill=255)
pts = [(cx+140*u_ - 520*u_*t - 0*u_, cyb-18*u_ - 60*u_*np.sin(t*np.pi)**2*(t>0.55) ) for t in np.linspace(0, 1, 40)]
cd.line(pts, fill=255, width=int(44*u_), joint='curve')
cd.ellipse([pts[-1][0]-22*u_, pts[-1][1]-22*u_, pts[-1][0]+22*u_, pts[-1][1]+22*u_], fill=255)
cmask = np.asarray(cm.resize((W, H), Image.LANCZOS), np.float32)/255
arr = np.asarray(im, np.float32)/255
inner = ndi.gaussian_filter(cmask, 9*S)
rimc = np.clip(cmask-inner, 0, 1)*2.2*sm(cyb/cs, cyb/cs-500*S, Y)
catc = np.array([0.055, 0.055, 0.10])[None, None, :] + rimc[..., None]*np.array([1.0, 0.80, 0.55])
# cat's soft shadow on the sill toward us
shc = ndi.gaussian_filter(np.roll(np.roll(cmask, int(60*S), 0), int(-40*S), 1), 22*S)*sill
arr = arr*(1-0.45*shc[..., None])
arr = arr*(1-cmask[..., None]) + catc*cmask[..., None]
im = Image.fromarray((np.clip(arr, 0, 1)*255).astype(np.uint8))
# ---------------- caption (pencil on the wall under the sill) ----------------
d = ImageDraw.Draw(im)
f1 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(70*S))
f2 = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf', int(44*S))
d.text((W/2, 3800*S), 'The Sixth Pane', font=f1, fill=(214, 206, 196), anchor='mm')
d.text((W/2, 3895*S), 'one yellow tissue: triangles folded once, twice, three, four, five times through a corner and set in a ring. It comes to 1, 2, 4, 8, 16 doubled hexagons, turned.',
       font=f2, fill=(160, 156, 170), anchor='mm')
d.text((W/2, 3955*S), 'Colour is only the number of layers.  Turned for ever, the star is the disc in the sixth pane: area × 2ⁿ → 2π / 3√3.',
       font=f2, fill=(160, 156, 170), anchor='mm')
im.save(out); print('saved', out)
