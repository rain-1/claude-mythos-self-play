"""EVERY STOREY AT ONCE -- sun print (cyanotype).   usage: storeys.py W out.png
A thread is laid along the graph of the tower of height n, x^x^...^x (n storeys), for n = 1..N, each for an equal share of
the exposure.  Doses add.  Where the towers agree the thread never moved and the paper stayed white; where even and odd
heights disagree for ever (x < e^-e) each prong got half the sun; where they are slow to agree there is fog.
Axes: across ln x, up ln(height) -- so one more storey is Y -> X e^Y, and the one-storey tower is the straight diagonal."""
import sys, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
from towers import all_storeys, X0, ETA, E
W = int(sys.argv[1]); OUT = sys.argv[2]; S = W/2048.0
def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r = gaussian_filter(r, sig, mode='wrap'); r -= r.mean(); return r/r.std()
paper = np.array([0.957, 0.937, 0.878]); img = np.ones((W, W, 3))*paper
img *= (1+0.016*noise((W, W), 0.9*S, 1)[..., None]+0.012*noise((W, W), 50*S, 2)[..., None])
blue_lo = np.array([0.40, 0.60, 0.77]); blue_hi = np.array([0.030, 0.105, 0.275])
def sunprint(dose, px0, py0, k, pad):
    PW = dose.shape[0]; Q = PW+2*pad
    expo = 1.0+0.05*noise((Q, Q), 120*S, 10+k)+0.03*noise((Q, Q), 12*S, 20+k)
    full = np.ones((Q, Q), np.float32); full[pad:pad+PW, pad:pad+PW] = dose
    full = gaussian_filter(full, 0.45*S)
    b = np.clip(expo*full, 0, 1)**0.80
    y2, x2 = np.mgrid[0:Q, 0:Q].astype(np.float32)
    b = np.clip(b*(1+0.035*noise((Q, Q), (1.2*S, 60*S), 30+k)), 0, 1)
    tb = pad*0.45*(1+0.8*noise((Q,), 9*S, 40+k)); tb2 = pad*0.45*(1+0.8*noise((Q,), 9*S, 50+k))
    coat = np.clip((x2-tb[:, None]*0.6-3*S)/(2.5*S), 0, 1)*np.clip((Q-tb2[:, None]*0.6-3*S-x2)/(2.5*S), 0, 1)
    coat *= np.clip((y2-4*S-0.25*tb[None, :])/(2.5*S), 0, 1)*np.clip((Q-4*S-0.25*tb2[None, :]-y2)/(2.5*S), 0, 1)
    col = blue_lo[None, None, :]*(1-b[..., None])+blue_hi[None, None, :]*b[..., None]
    t = np.clip(b*2.4, 0, 1)[..., None]; unexp = paper*np.array([0.975, 0.985, 0.99])
    col = unexp*(1-t)+col*t
    col *= (1+0.03*noise((Q, Q), 0.8*S, 70+k)[..., None])
    sl = (slice(py0-pad, py0-pad+Q), slice(px0-pad, px0-pad+Q)); a_ = coat[..., None]
    img[sl] = img[sl]*(1-a_)+col*a_
XA, XB = -4.75, 0.70; YA, YB = -3.55, 1.90                     # ln x, ln h  (square: 6.68 x 6.68)
def panel(N, PW, SS, k=1.0, gam=2.6, pins=True):
    Q = PW*SS; acc = np.zeros((Q, Q), np.float64)
    X = np.concatenate([np.linspace(XA, 1/E-0.03, 1400), 1/E-0.03+0.031*np.linspace(0, 1, 500)[1:]**1, np.linspace(1/E+0.001, XB, 2600)[1:]])
    H = all_storeys(np.exp(X), N)
    PX = (X-XA)/(XB-XA)*Q
    for n in range(N):
        with np.errstate(divide='ignore'): Y = np.log(H[n])
        Y = np.minimum(Y, YB+3)
        PY = (YB-Y)/(YB-YA)*Q
        im = Image.new('L', (Q, Q), 255); dr = ImageDraw.Draw(im)
        pts = list(zip(PX.tolist(), PY.tolist()))
        dr.line(pts, fill=0, width=max(int(round(3.4*k*S*SS)), 1), joint='curve')
        acc += np.asarray(im, np.float64)
    acc = np.asarray(Image.fromarray((acc/N).astype(np.float32)).resize((PW, PW), Image.LANCZOS), np.float64)/255
    dose = np.clip(acc, 0, 1)**gam
    if pins:                                                    # two pins that never move: (ln x, ln h) = (-e, -1) and (1/e, 1)
        im = Image.new('L', (Q, Q), 255); dr = ImageDraw.Draw(im)
        for (X_, Y_) in [(-E, -1.0), (1/E, 1.0), (0.0, 0.0)]:
            cx = (X_-XA)/(XB-XA)*Q; cy = (YB-Y_)/(YB-YA)*Q; r = (6.0 if X_ else 3.6)*k*S*SS; dr.ellipse([cx-r, cy-r, cx+r, cy+r], fill=0)
        dose = dose*np.asarray(im.resize((PW, PW), Image.LANCZOS), np.float64)/255
    return dose.astype(np.float32)
PB = int(1060*S); PWs = int(296*S); gx = int(62*S); pad = int(26*S)
oxb = (W-PB)//2; oy = int(200*S); oxs = (W-5*PWs-4*gx)//2; oys = oy+PB+int(128*S)
NB = 64
sunprint(panel(NB, PB, 2, 1.25, 4.2), oxb, oy, 60, pad)
SM = [2, 4, 8, 16, 32]
for i, N in enumerate(SM):
    sunprint(panel(N, PWs, 3, 0.62, 2.2), oxs+i*(PWs+gx), oys, 10*i, int(18*S))
im = Image.fromarray((np.clip(img, 0, 1)*255+.5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz*S))
DJ = lambda sz: ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(sz*S))
pc = (78, 78, 90); rc = (205, 52, 42)
# pencil ticks under the big panel
ty = oy+PB+pad+int(2*S)
for X_, lab in [(-E, 'x = exp(\u2212e)'), (0.0, 'x = 1'), (1/E, 'x = exp(1/e)')]:
    cx = oxb+(X_-XA)/(XB-XA)*PB
    dr.line([(cx, ty), (cx, ty+int(9*S))], fill=pc, width=max(int(1.3*S), 1)); dr.text((cx, ty+int(11*S)), lab, font=DJ(13.5), fill=pc, anchor='ma' if X_ < 0.3 else 'la')
dr.text((oxb-pad+int(4*S), ty+int(34*S)), f'storeys 1 to {NB}', font=F('Italic', 27), fill=pc)
dr.text((oxb+PB+pad-int(4*S), ty+int(35*S)), f'each for 1/{NB} of the exposure', font=F('Regular', 25), fill=rc, anchor='ra')
for i, N in enumerate(SM):
    px0 = oxs+i*(PWs+gx)
    dr.text((px0-int(12*S), oys+PWs+int(22*S)), f'storeys 1 to {N}', font=F('Italic', 19.5), fill=pc)
dr.text((oxs-int(18*S), int(96*S)), 'Every Storey at Once', font=F('Regular', 56), fill=pc)
by = oys+PWs+int(70*S); bx = oxs-int(18*S)
L = ['A thread laid along the tower of one storey, x; then moved to the tower of two, x to the x; then three; each for an equal share of the sun.',
     'Where the towers agree the thread never moved and the paper stayed white. Left of the first pin the even storeys and the odd storeys',
     'never agree, and each prong got half the light. Right of the last pin every tower leaves by the top of the sheet, a little later each time.']
for i, l in enumerate(L): dr.text((bx, by+int(33*i*S)), l, font=F('Italic', 25.5), fill=pc)
dr.text((bx, by+int(112*S)), 'MathOverflow 417026.  Across: ln x.  Up: ln of the tower, so one more storey is Y → X eʸ and the first thread is the straight diagonal.  '
        'Pins at (−e, −1), (0, 0) and (1/e, 1).  The fog beside the outer pins is why the integrals settle so slowly.', font=DJ(14.6), fill=pc)
im.save(OUT); print('saved', OUT)
