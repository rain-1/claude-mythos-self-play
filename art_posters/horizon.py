"""HULL DOWN (Phil.SE 145080, Kant A759/B787: from a small patch of a sphere you can know its size).
Five identical schooners, 40 m to the truck, at 1.0, 1.75, 2.5, 3.25, 4.0 km, seen from 12 m above the
sea of a world of radius 100 km through a long lens (16,000 px per radian).  Every ship is drawn whole
and then cut at the horizon it is behind: elevation of a point at distance d, height y is
(y - h)/d - d/2R.   usage: horizon.py W out.png   (W = 3072 final)"""
import sys, numpy as np, math
from gouache import *
W0, H0 = 3072, 4096
Wd = int(sys.argv[1]); out = sys.argv[2]; K = Wd/W0
S = Sheet(Wd, int(H0*K), seed=31)
def k(v): return v*K
X0, X1, Y0, Y1 = 110, 2962, 110, 3400
RW, HE, FL, YE = 100000., 12., 14000., 1330.
DH = math.sqrt(2*RW*HE); DIP = math.sqrt(2*HE/RW)
def elev(d, y): return (y-HE)/d - d/(2*RW)
def sy(d, y): return YE - FL*elev(d, y)
YHOR = YE + FL*DIP
SHIPS = [(1000., 570), (1750., 1300), (2500., 1770), (3250., 2115), (4000., 2400)]   # (distance m, screen x)
HS = 40.
print('horizon at %.0f m, dip %.4f rad, y=%.0f' % (DH, DIP, YHOR))
for d, x in SHIPS:
    hid = max(0, d-DH)**2/(2*RW); print('ship %5.0f m: hidden %.1f m, %.0f px tall, %.0f px showing' % (d, hid, FL*HS/d, FL*max(HS-hid, 0)/d))

C = {n: rgb(h) for n, h in dict(
    sky0='#3f9fca', sky1='#86cbdc', sky2='#c4e8e0', cl='#fffaf0', clb='#f3b9a4', clb2='#b9a7cf',
    s0='#0c4f6b', s1='#16788a', s2='#49aaa3', foam='#f4fbf4', hull='#1b3358', red='#dc4a2c', sail='#fffaf0', sail2='#f3e3bf', wood='#8a5a3c',
    grass='#e9b93e', grass2='#c98f2e', rock='#7a5a6a', rock2='#5a4058', coat='#d9412b', coat2='#a82f27', navy='#17335c', skin='#e6ab84', hair='#3a2530',
    scarf='#f6c443', brass='#c9973a', cream='#f6edd9', gull='#fffaf0', lh='#fffaf0').items()}
def rect(d, s, x0, y0, x1, y1): d.rectangle([k(x0)*s, k(y0)*s, k(x1)*s, k(y1)*s], fill=255)
def poly(d, s, p): d.polygon([(k(x)*s, k(y)*s) for x, y in p], fill=255)
def ell(d, s, cx, cy, rx, ry): d.ellipse([k(cx-rx)*s, k(cy-ry)*s, k(cx+rx)*s, k(cy+ry)*s], fill=255)
def line(d, s, p, q, w): d.line([k(p[0])*s, k(p[1])*s, k(q[0])*s, k(q[1])*s], fill=255, width=max(1, int(round(k(w)*s))))
H, Wp = S.H, S.W
pic = S.mask(lambda d, s: rect(d, s, X0, Y0, X1, Y1))
M = lambda f: S.mask(f)

# ---------- sky ----------
S.coat(pic, C['sky2'], wobble=0, rim=0)
skym = M(lambda d, s: rect(d, s, X0, Y0, X1, YHOR+2))
S.spatter(skym, C['sky1'], 1-ramp(H, Wp, k(600), k(YHOR-60), 0.8), size=k(2.4)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(350), k(800))), C['sky1'], wobble=0, rim=0)
S.spatter(skym, C['sky0'], (1-ramp(H, Wp, k(Y0), k(900), 0.9))*0.95, size=k(2.6)+0.6)
S.coat(skym*(1-ramp(H, Wp, k(Y0), k(380))), C['sky0'], wobble=0, rim=0)
# wind-leaning cumulus towers: stacked lobes, each layer shifted downwind
def tower(cx, base, w, h, seed, lean=0.35):
    r = np.random.default_rng(seed); lobes = []
    for i in range(26):
        t = r.uniform(0, 1)**1.3; ww = w*(1-0.72*t)
        lobes.append((cx+lean*h*t+r.uniform(-.5, .5)*ww, base-h*t, (0.12+0.14*r.random())*w*(1-0.5*t)))
    m = M(lambda d, s: ([ell(d, s, x, y, rr, rr*0.82) for x, y, rr in lobes], rect(d, s, cx-w*0.5, base-w*0.09, cx+w*0.5+lean*h*0.1, base+w*0.02)))
    m = m*(1-ramp(H, Wp, k(base), k(base+3)))
    S.coat(m, C['cl'], wobble=2.5)
    sh = M(lambda d, s: [ell(d, s, x+rr*0.35, y+rr*0.5, rr*0.9, rr*0.62) for x, y, rr in lobes])
    S.coat(m*sh, C['clb'], opacity=0.33, wobble=2.5, rim=0)
    S.coat(m*ramp(H, Wp, k(base-w*0.16), k(base-w*0.02)), C['clb2'], opacity=0.6, wobble=0, rim=0, dry=0.2)
tower(2280, 1180, 900, 760, 4); tower(330, 880, 520, 300, 9, 0.35); tower(1500, 760, 520, 300, 12, 0.45)
tower(2860, 1420, 420, 200, 15, 0.3); tower(1240, 1440, 380, 150, 17, 0.3)
def gulls(d, s):
    r = np.random.default_rng(3)
    for x, y, a in ((1960, 520, 44), (2110, 450, 34), (1850, 420, 26), (420, 820, 30), (2650, 300, 24), (540, 760, 20)):
        for sg in (-1, 1):
            poly(d, s, [(x, y), (x+sg*a*0.5, y-a*0.42), (x+sg*a, y-a*0.2), (x+sg*a*0.5, y-a*0.26)])
S.coat(M(gulls), C['navy'], wobble=0, rim=0)

# ---------- sea ----------
seam = M(lambda d, s: rect(d, s, X0, YHOR, X1, Y1))
S.coat(seam, C['s2'], wobble=0, rim=0)
S.spatter(seam, C['s1'], ramp(H, Wp, k(YHOR+10), k(YHOR+520), 0.55), size=k(2.6)+0.6)
S.coat(seam*ramp(H, Wp, k(YHOR+300), k(YHOR+800)), C['s1'], wobble=0, rim=0)
S.spatter(seam, C['s0'], ramp(H, Wp, k(YHOR+700), k(Y1-300), 0.8), size=k(3)+0.6)
S.coat(seam*ramp(H, Wp, k(Y1-800), k(Y1-100)), C['s0'], wobble=0, rim=0)
# whitecaps: random crests, uniform on the water (in distance and bearing), size 1/d
r = np.random.default_rng(6); caps = []
for _ in range(2600):
    d_ = math.sqrt(r.uniform(60**2, DH**2)); x = r.uniform(X0, X1); y = sy(d_, 0)
    if y > YHOR+3: caps.append((x, y, FL*r.uniform(1.5, 4.5)/d_, FL*r.uniform(0.25, 0.45)/d_*HE/d_*3+1.6))
def capfn(d, s):
    for x, y, L, t in caps: poly(d, s, [(x-L/2, y), (x-L*0.1, y-t), (x+L*0.2, y-t*0.8), (x+L/2, y), (x+L*0.15, y+t*0.25), (x-L*0.2, y+t*0.3)])
S.coat(M(capfn)*seam, C['foam'], wobble=0, rim=0, opacity=0.9)

# ---------- the ships: far first; each drawn whole, then cut by the horizon it lies beyond ----------
def ship(dist, x):
    u = FL/dist                                  # px per metre
    yw = sy(dist, 0.)                            # where the waterline would be drawn
    P = lambda mx, my: (x+mx*u, yw-my*u)          # ship metres -> screen
    cut = M(lambda d, s: rect(d, s, X0, Y0, X1, YHOR if dist > DH else Y1))
    c = lambda f, col, **kw: S.coat(M(f)*cut, C[col], **{'wobble': 0.7 if u > 6 else 0.0, 'rim': 0, **kw})
    if dist <= DH: c(lambda d, s: ell(d, s, x+2*u, yw+0.5*u, 26*u, 1.6*u), 's0', opacity=0.6)      # shadow on the water
    c(lambda d, s: (line(d, s, P(-6, 3), P(-6, 34), 0.45*u), line(d, s, P(7, 3), P(7, 40), 0.45*u), line(d, s, P(-21, 5), P(-30, 7.5), 0.4*u)), 'wood')
    c(lambda d, s: poly(d, s, [P(-22, 5.5), P(20, 5.2), P(22, 6.2), P(17, 0), P(-16, 0), P(-24, 4.8)]), 'hull')
    c(lambda d, s: poly(d, s, [P(-23.2, 3.6), P(18.8, 2.4), P(17.9, 1.2), P(-21.0, 2.0)]), 'red')
    c(lambda d, s: poly(d, s, [P(-22, 5.5), P(20, 5.2), P(20.3, 6.0), P(-22.3, 6.3)]), 'sail2')
    # sails (wind from the left): main, fore, two jibs, topsail
    c(lambda d, s: (poly(d, s, [P(7.6, 7), P(7.6, 31), P(20, 27), P(22.5, 8)]), poly(d, s, [P(-5.4, 7), P(-5.4, 27), P(5.5, 24), P(6.2, 8)]),
                    poly(d, s, [P(-6.6, 33), P(-29.5, 7.8), P(-9, 8.6)]), poly(d, s, [P(7.6, 32.5), P(7.6, 39.5), P(18.5, 28.2)])), 'sail')
    c(lambda d, s: (poly(d, s, [P(15, 28.6), P(20, 27), P(22.5, 8), P(17, 7.8)]), poly(d, s, [P(2, 25), P(5.5, 24), P(6.2, 8), P(2.6, 7.8)]),
                    poly(d, s, [P(-13, 26), P(-9, 8.6), P(-16, 8.3)])), 'sail2')
    c(lambda d, s: (poly(d, s, [P(7.6, 17), P(21.3, 16.4), P(21.6, 14.2), P(7.6, 14.6)]), poly(d, s, [P(-5.4, 16), P(5.85, 15.5), P(5.95, 13.4), P(-5.4, 13.8)])), 'red')
    c(lambda d, s: poly(d, s, [P(7.2, 40), P(13, 39), P(7.2, 38)]), 'red')                         # pennant at the truck, 40 m
for dist, x in sorted(SHIPS, reverse=True): ship(dist, x)
# the sea in front of the horizon is redrawn nowhere: ships beyond DH were clipped at YHOR

# ---------- headland with a light, far right ----------
dl = 1400.; ul = FL/dl; yl = sy(dl, 0)
S.coat(M(lambda d, s: poly(d, s, [(X1+20, yl+10), (2560, yl+6), (2640, yl-14*ul*0.4), (2800, yl-9*ul), (X1+20, yl-13*ul)]))*pic, C['rock'], wobble=2)
S.coat(M(lambda d, s: poly(d, s, [(2660, yl-6*ul*0.5), (2800, yl-9*ul), (X1+20, yl-13*ul), (X1+20, yl-9*ul), (2810, yl-6*ul)]))*pic, C['grass'], wobble=2, rim=0)
lx, lb = 2850, yl-9.6*ul
S.coat(M(lambda d, s: poly(d, s, [(lx-2.2*ul, lb), (lx+2.2*ul, lb), (lx+1.5*ul, lb-18*ul), (lx-1.5*ul, lb-18*ul)])), C['lh'], wobble=0.6)
S.coat(M(lambda d, s: (rect(d, s, lx-2.0*ul, lb-8*ul, lx+2.0*ul, lb-4.5*ul), rect(d, s, lx-1.7*ul, lb-15*ul, lx+1.7*ul, lb-11.5*ul), poly(d, s, [(lx-2.2*ul, lb-20.3*ul), (lx+2.2*ul, lb-20.3*ul), (lx, lb-24*ul)]))), C['red'], wobble=0, rim=0)
S.coat(M(lambda d, s: rect(d, s, lx-1.6*ul, lb-20.3*ul, lx+1.6*ul, lb-18*ul)), C['scarf'], wobble=0, rim=0)

# ---------- the cliff top and the watcher ----------
xs_ = np.linspace(X0-20, 2100, 60)
edge = 3060+120*np.sin(xs_/330.)+(np.clip(xs_-X0, 0, None)/1990.)**2.2*420
S.coat(M(lambda d, s: poly(d, s, list(zip(xs_, edge+70))+[(2100, Y1+30), (X0-20, Y1+30)]))*pic, C['rock2'], wobble=3)
S.coat(M(lambda d, s: poly(d, s, list(zip(xs_, edge))+[(2040, Y1+30), (X0-20, Y1+30)]))*pic, C['grass'], wobble=3)
gr = np.random.default_rng(2)
S.coat(M(lambda d, s: [poly(d, s, [(x, y), (x+9, y), (x+26+gr.uniform(0, 26), y-gr.uniform(38, 84))]) for x, y in zip(gr.uniform(X0, 1900, 520), gr.uniform(3020, Y1+40, 520)) if y > np.interp(x, xs_, edge)+25])*pic, C['grass2'], wobble=0, rim=0)

def watcher(px, py, h):
    c = lambda f, col, **kw: S.coat(M(f), C[col], **{'wobble': 1.5, **kw})
    q = lambda a, b: (px+a*h, py-b*h)
    c(lambda d, s: ell(d, s, px+h*.22, py+h*.012, h*.32, h*.028), 'grass2', rim=0)
    c(lambda d, s: (poly(d, s, [q(-.085, .30), q(-.015, .30), q(-.02, .02), q(-.08, .02)]), poly(d, s, [q(.015, .30), q(.085, .30), q(.08, .02), q(.02, .02)])), 'navy')
    c(lambda d, s: (poly(d, s, [q(-.095, .035), q(-.01, .035), q(-.01, 0), q(-.12, 0)]), poly(d, s, [q(.01, .035), q(.095, .035), q(.11, 0), q(.01, 0)])), 'hair', rim=0)
    # coat, flaring downwind (to the right)
    coat = [q(-.105, .80), q(.105, .80), q(.115, .56), q(.17, .40), q(.30, .25), q(.19, .245), q(.16, .215), q(-.13, .22), q(-.115, .56)]
    c(lambda d, s: poly(d, s, coat), 'coat')
    c(lambda d, s: poly(d, s, [q(.03, .80), q(.105, .80), q(.115, .56), q(.17, .40), q(.30, .25), q(.19, .245), q(.16, .215), q(.07, .218), q(.05, .56)]), 'coat2', rim=0, opacity=0.75)
    c(lambda d, s: poly(d, s, [q(-.118, .575), q(.118, .575), q(.12, .545), q(-.118, .545)]), 'navy', rim=0)
    # left arm down, hand in pocket; right arm up to the glass
    c(lambda d, s: poly(d, s, [q(-.105, .80), q(-.155, .62), q(-.135, .47), q(-.10, .47), q(-.105, .62), q(-.07, .76)]), 'coat2')
    c(lambda d, s: (poly(d, s, [q(.105, .80), q(.215, .735), q(.20, .70), q(.085, .745)]), poly(d, s, [q(.215, .735), q(.185, .715), q(.15, .875), q(.18, .885)])), 'coat')
    # spyglass: from the eye out to the right and a little up, three draws
    c(lambda d, s: (poly(d, s, [q(.02, .884), q(.20, .907), q(.20, .883), q(.02, .864)]), poly(d, s, [q(.20, .912), q(.30, .925), q(.30, .893), q(.20, .879)])), 'brass', wobble=0.8)
    c(lambda d, s: poly(d, s, [q(.30, .93), q(.325, .934), q(.325, .892), q(.30, .889)]), 'navy', wobble=0.5, rim=0)
    c(lambda d, s: ell(d, s, px+h*.165, py-h*.89, h*.026, h*.022), 'skin', rim=0)   # the hand on the first draw
    # head, hair in the wind, beret
    c(lambda d, s: rect(d, s, px-h*.028, py-h*.835, px+h*.028, py-h*.79), 'skin', rim=0)
    c(lambda d, s: ell(d, s, px, py-h*.885, h*.058, h*.066), 'skin', rim=0)
    c(lambda d, s: (ell(d, s, px-h*.006, py-h*.892, h*.062, h*.064), poly(d, s, [q(-.02, .95), q(.06, .93), q(.15, .87), q(.11, .86), q(.16, .83), q(.10, .825), q(.12, .79), q(.03, .825), q(-.05, .84)])), 'hair', rim=0)
    c(lambda d, s: ell(d, s, px+h*.004, py-h*.943, h*.074, h*.03), 'navy', rim=0)
    # scarf: a band at the neck and two tails streaming
    tails = []
    for j, (y0, amp, L) in enumerate(((.815, .016, .34), (.80, .02, .27))):
        t = np.linspace(0, 1, 30); up = [(0.02+L*tt, y0+amp*math.sin(tt*7+j)+0.05*tt*(1-j*0.6)+0.02*(1-tt)) for tt in t]; lo = [(0.02+L*tt, y0+amp*math.sin(tt*7+j+0.5)+0.05*tt*(1-j*0.6)-0.022*(1-tt*0.5)) for tt in t[::-1]]
        tails.append([q(a, b) for a, b in up+lo])
    c(lambda d, s: [poly(d, s, t_) for t_ in tails], 'scarf')
    c(lambda d, s: poly(d, s, [q(-.06, .835), q(.06, .835), q(.065, .795), q(-.065, .795)]), 'scarf')
watcher(700, 3215, 1500)

# ---------- frame + type ----------
S.coat(1-pic, S.paper, wobble=0, rim=0, drag=0.0, mottle=0.012)
T = lambda its: S.text_mask([tuple(k(v) if i in (0, 1, 4, 7) else v for i, v in enumerate(it)) for it in its])
CXm = 1536
S.coat(T([(CXm, 3455, 'HULL DOWN', 'Limelight-Regular.ttf', 330, 'mt')]), C['navy'], wobble=0.8)
S.coat(T([(CXm, 3812, 'THE SEA TELLS YOU THE SIZE OF THE WORLD', 'JosefinSans[wght].ttf', 84, 'mt', 700, 10)]), C['red'], wobble=0.6, rim=0)
S.coat(T([(CXm, 3922, 'FIVE SHIPS ALIKE, 750 M APART, WATCHED FROM 12 M UP:  0, 0.2, 4.5, 14.5 AND 30 M OF EACH ARE HIDDEN   —   SO THIS ONE IS 100 KM IN RADIUS', 'JosefinSans[wght].ttf', 36, 'mt', 600, 2)]), C['navy'], wobble=0, rim=0)
save(S.finish(), out)
