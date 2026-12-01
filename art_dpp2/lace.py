"""THE THREAD THROUGH THE LACE -- sun print (cyanotype), the long view.   usage: lace.py W field.npz out.png
Now x is any complex number.  Each point of the paper was covered for the share of the exposure its tower spends there:
towers that settle to one height never moved (white, the two-lobed Shell-Thron region); towers that settle to p heights
share the light among p prongs (1/p); towers that leave by the top were covered only until they left (dark).
The island of the other sheets lives on the one horizontal thread: the real axis, pinned at e^-e, 1 and e^(1/e)."""
import sys, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
W = int(sys.argv[1]); d = np.load(sys.argv[2]); OUT = sys.argv[3]; S = W/2048.0; E = math.e
XA, XB, YA, YB, NIT = -3.2, 4.8, -4.0, 4.0, int(d['N']) if 'N' in d else 400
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
esc = d['esc'].astype(np.float32); per = d['per']
N0 = esc.max()
cov = np.where(esc > 0, 0.34*np.clip((esc-2)/80.0, 0, 1)**0.5, np.where(per == 99, 0.30, 1.0/np.maximum(per, 1)**0.42))
PB = int(1560*S); pad = int(30*S); ox = (W-PB)//2; oy = int(190*S)
SSf = cov.shape[0]//PB
cov = cov[:PB*SSf, :PB*SSf].reshape(PB, SSf, PB, SSf).mean((1, 3))
# the thread along the real axis and its three pins
Q = PB*3; im = Image.new('L', (Q, Q), 0); dr = ImageDraw.Draw(im)
X_ = lambda x: (x-XA)/(XB-XA)*Q; Y0 = (YB-0.0)/(YB-YA)*Q
dr.line([(0, Y0), (Q, Y0)], fill=255, width=max(int(round(2.2*S*3)), 1))
for xv, r in ((math.exp(-E), 6.0), (1.0, 4.0), (math.exp(1/E), 6.0)):
    r *= S*3; dr.ellipse([X_(xv)-r, Y0-r, X_(xv)+r, Y0+r], fill=255)
thr = np.asarray(im.resize((PB, PB), Image.LANCZOS), np.float32)/255
cov = np.maximum(cov, thr)
dose = (1-cov)**1.25
sunprint(dose.astype(np.float32), ox, oy, 60, pad)
out = Image.fromarray((np.clip(img, 0, 1)*255+.5).astype(np.uint8)).convert('RGB')
big = out.resize((W*2, W*2), Image.LANCZOS) if W <= 2048 else out; kk = 2 if W <= 2048 else 1; db = ImageDraw.Draw(big)
for xv in (math.exp(-E), math.exp(1/E)):
    cx = (ox+(xv-XA)/(XB-XA)*PB)*kk; cy = (oy+(YB-0.0)/(YB-YA)*PB)*kk; r = 13*S*kk
    db.ellipse([cx-r, cy-r, cx+r, cy+r], outline=(205, 52, 42), width=max(int(2.4*S*kk), 1))
out = big.resize((W, W), Image.LANCZOS) if kk == 2 else big
dr = ImageDraw.Draw(out)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz*S))
DJ = lambda sz: ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(sz*S))
pc = (78, 78, 90); rc = (205, 52, 42)
xl = ox-pad+int(4*S)
dr.text((xl, int(84*S)), 'The Thread Through the Lace', font=F('Regular', 56), fill=pc)
ty = oy+PB+pad+int(6*S)
# red stamp at x = 1 on the margin, pencil ticks for the pins
for xv, lab, sp, c in ((math.exp(-E), 'e', '−e', pc), (1.0, '1', '', rc), (math.exp(1/E), 'e', '1/e', pc)):
    cx = ox+(xv-XA)/(XB-XA)*PB
    dr.line([(cx, ty-int(2*S)), (cx, ty+int(9*S))], fill=c, width=max(int(1.4*S), 1))
    wb = dr.textlength(lab, font=DJ(14)); dr.text((cx-wb/2-(dr.textlength(sp, font=DJ(9.5))/2 if sp else 0), ty+int(12*S)), lab, font=DJ(14), fill=c)
    if sp: dr.text((cx+wb/2-dr.textlength(sp, font=DJ(9.5))/2, ty+int(8*S)), sp, font=DJ(9.5), fill=c)
L = ['Let x be any complex number. White: the tower settles to one height, and the thread laid along it never moved. Blue: it settles to',
     'two, three, more heights in turn, darker the more there are to share the sun. Darkest: the tower leaves by the top of the sheet. The island of the other',
     'sheets is cut along the one straight thread, the real numbers. Its horn and its cliff are the two red rings, where the thread leaves the white.']
by = ty+int(46*S)
for i, l in enumerate(L): dr.text((xl, by+int(33*i*S)), l, font=F('Italic', 25.5), fill=pc)
dr.text((xl, by+int(110*S)), 'MathOverflow 417026, the long view.  The plane of x from −3.2 − 4i to 4.8 + 4i; up to %d storeys; periods 1 to 32 found by recurrence.  '
        'The white two-lobed region is the Shell–Thron region; the real axis leaves it at exp(−e) and exp(1/e).' % NIT, font=DJ(14.4), fill=pc)
out.save(OUT); print('saved', OUT)
