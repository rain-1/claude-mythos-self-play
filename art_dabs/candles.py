"""Nobody Can Unburn a Candle  --  a Winternitz one-time signature (the atom of SPHINCS+/XMSS), in dabs.

Message  ->  SHA-256  ->  64 hex digits d_1..d_64, plus 3 checksum digits of  C = sum(15 - d_i).
Candle i starts with 15 rings of wax; burning one ring = hashing once.
    secret key   the unburnt candle           sk_i
    signature    candle i burnt d_i rings     H^d_i(sk_i)       (what you see)
    public key   the dish it stands in        H^15(sk_i)
Ring colour = first byte of the chain value at that height, so every ring you can see is something
anyone can compute from the top of the candle.  The rings that are gone are known to the signer only.
To forge another message some candle would have to be TALLER: lowering message candles lowers
sum(15 - d), i.e. raises nothing ... but the three checksum candles then must grow.
"""
import sys, hashlib
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
import dabs

MSG = b"nobody can unburn a candle"
SEED = b"art_dabs 2026-12-06"
W = 16


def H(b):
    return hashlib.sha256(b).digest()


def wots(msg=MSG):
    dig = H(msg).hex()
    d = [int(c, 16) for c in dig]
    C = sum(W - 1 - x for x in d)
    cs = [(C >> 8) & 15, (C >> 4) & 15, C & 15]
    digits = d + cs
    chains = []
    for i in range(len(digits)):
        v = H(SEED + bytes([i])); ch = [v]
        for j in range(W - 1):
            v = H(v); ch.append(v)
        chains.append(ch)                       # ch[j] = H^j(sk)
    return dig, digits, C, chains


def verify(msg, sig, pk):
    dig = H(msg).hex(); d = [int(c, 16) for c in dig]
    C = sum(W - 1 - x for x in d); d += [(C >> 8) & 15, (C >> 4) & 15, C & 15]
    for di, s, p in zip(d, sig, pk):
        v = s
        for j in range(W - 1 - di):
            v = H(v)
        if v != p:
            return False
    return True


def ramp(t, stops):
    t = np.asarray(t, np.float32)
    out = np.zeros(t.shape + (3,), np.float32)
    ts = [s[0] for s in stops]
    for k in range(3):
        out[..., k] = np.interp(t, ts, [s[1][k] for s in stops])
    return out


def build(S, seed=2):
    rng = np.random.default_rng(seed)
    u = S / 4096.0
    dig, digits, C, chains = wots()
    sig = [chains[i][digits[i]] for i in range(67)]; pk = [chains[i][15] for i in range(67)]
    assert verify(MSG, sig, pk)
    RING = 31 * u; CW = 104 * u; DISH = 46 * u
    pos = []
    for i in range(64):
        r, c = divmod(i, 16)
        pos.append((308 * u + c * 232 * u, (905 + r * 690) * u))
    for j in range(3):
        pos.append(((2048 + (j - 1) * 300) * u, 3780 * u))
    tops = []
    for i, (x, yb) in enumerate(pos):
        tops.append((x, yb - DISH - (15 - digits[i]) * RING))
    # ---- light field from the 67 flames
    q = 4; s4 = S // q
    imp = np.zeros((s4, s4), np.float32)
    for (x, y) in tops:
        imp[int((y - 55 * u) / q), int(x / q)] += 1
    yy, xx = np.mgrid[-s4:s4, -s4:s4].astype(np.float32)
    r2 = (xx ** 2 + yy ** 2) * q * q / (u * u)
    ker = 1.0 / (1 + r2 / 62.0 ** 2) ** 1.35 + 0.012 / (1 + r2 / 600.0 ** 2)
    from scipy.signal import fftconvolve
    L = fftconvolve(imp, ker, mode='same')
    L = ndi.zoom(L, q, order=1)[:S, :S]
    g = 1 - np.exp(-1.25 * L)
    M = ramp(g, [(0, (0.05, 0.06, 0.30)), (0.12, (0.08, 0.10, 0.42)), (0.26, (0.20, 0.14, 0.55)), (0.42, (0.50, 0.20, 0.58)), (0.58, (0.86, 0.34, 0.44)),
                 (0.74, (0.98, 0.60, 0.26)), (0.90, (1.0, 0.86, 0.42)), (1.0, (1.0, 0.97, 0.75))])
    ys = np.arange(S, dtype=np.float32)[:, None] / S
    # table top below
    table = ys > 3170 / 4096
    tcol = ramp(g, [(0, (0.12, 0.05, 0.24)), (0.2, (0.30, 0.08, 0.30)), (0.5, (0.66, 0.22, 0.26)), (0.75, (0.94, 0.52, 0.22)), (1, (1.0, 0.84, 0.48))])
    M = np.where(np.broadcast_to(table[..., None], M.shape), tcol, M)
    img = Image.fromarray((np.clip(M, 0, 1) * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)

    def c8(c, f=1.0):
        return tuple(int(max(0, min(1, v * f)) * 255) for v in c)

    def hue(b, s=0.62, v=1.0):
        return tuple(dabs.hsv2rgb(np.array([b[0] / 256.0]), np.array([s * (0.8 + 0.2 * b[1] / 255)]), np.array([v]))[0])
    # shelves
    for r in range(4):
        yb = (905 + r * 690) * u
        dr.rectangle([190 * u, yb, 3906 * u, yb + 26 * u], fill=c8((0.86, 0.50, 0.34)))
        dr.rectangle([190 * u, yb + 26 * u, 3906 * u, yb + 74 * u], fill=c8((0.30, 0.12, 0.34)))
    # brass tray for the checksum
    dr.ellipse([(2048 - 620) * u, (3780 - 60) * u, (2048 + 620) * u, (3780 + 90) * u], fill=c8((0.55, 0.36, 0.20)))
    dr.ellipse([(2048 - 590) * u, (3780 - 50) * u, (2048 + 590) * u, (3780 + 62) * u], fill=c8((0.96, 0.74, 0.30)))
    M = np.asarray(img).astype(np.float32) / 255
    img = Image.fromarray((M * 255).astype(np.uint8)); dr = ImageDraw.Draw(img)
    atoms = dict(x=[], y=[], col=[], L=[], W=[], th=[])

    def atom(x, y, col, L_, W_, th=0.0):
        atoms['x'].append(x); atoms['y'].append(y); atoms['col'].append(col); atoms['L'].append(L_); atoms['W'].append(W_); atoms['th'].append(th)
    for i, (x, yb) in enumerate(pos):
        d = digits[i]; n = 15 - d
        ytop = yb - DISH - n * RING
        # dish = public key
        pc = hue(pk[i], 0.75, 0.80)
        dr.polygon([(x - CW * 0.80, yb - DISH), (x + CW * 0.80, yb - DISH), (x + CW * 0.52, yb), (x - CW * 0.52, yb)], fill=c8(pc, 0.9))
        dr.polygon([(x - CW * 0.80, yb - DISH), (x - CW * 0.30, yb - DISH), (x - CW * 0.20, yb), (x - CW * 0.52, yb)], fill=c8(pc, 1.25))
        dr.rectangle([x - CW * 0.86, yb - DISH - 7 * u, x + CW * 0.86, yb - DISH + 5 * u], fill=c8((1.0, 0.86, 0.50)))
        # rings, bottom r=1 .. top r=n ; ring r shows H^(15-r)(sk)
        for r in range(1, n + 1):
            y1 = yb - DISH - (r - 1) * RING; y0 = y1 - RING
            lightf = 0.50 + 0.50 * np.exp(-(y0 - ytop) / (230 * u))
            base = np.array(hue(chains[i][15 - r], 0.60, 1.0))
            warm = np.array([1.0, 0.93, 0.62])
            glowt = 0.55 * np.exp(-(y0 - ytop) / (60 * u))            # wax glows near the flame
            col = (base * (1 - glowt) + warm * glowt) * lightf
            # cylinder: light band left of centre, shadow at the right edge
            for (a, b, f) in [(-0.5, -0.30, 0.80), (-0.30, 0.05, 1.08), (0.05, 0.30, 0.92), (0.30, 0.5, 0.66)]:
                cc = col * f
                if f < 0.9:
                    cc = cc * 0.75 + np.array([0.25, 0.16, 0.50]) * 0.25 * lightf
                dr.rectangle([x + a * CW, y0, x + b * CW, y1], fill=c8(cc))
        # flame
        fy = ytop
        dr.line([(x, fy), (x, fy - 16 * u)], fill=c8((0.2, 0.1, 0.2)), width=max(1, int(5 * u)))
        fl = [(x, fy - 112 * u), (x + 15 * u, fy - 70 * u), (x + 23 * u, fy - 38 * u), (x + 15 * u, fy - 12 * u), (x, fy - 6 * u),
              (x - 15 * u, fy - 12 * u), (x - 23 * u, fy - 38 * u), (x - 15 * u, fy - 70 * u)]
        dr.polygon(fl, fill=c8((1.0, 0.72, 0.20)))
        dr.polygon([(x, fy - 92 * u), (x + 11 * u, fy - 48 * u), (x + 9 * u, fy - 20 * u), (x - 9 * u, fy - 20 * u), (x - 11 * u, fy - 48 * u)], fill=c8((1.0, 0.98, 0.78)))
        atom(x, fy - 13 * u, (0.35, 0.55, 1.0), 20 * u, 11 * u)
        atom(x, fy - 100 * u, (1.0, 0.60, 0.15), 22 * u, 10 * u, np.pi / 2)
    M = np.asarray(img).astype(np.float32) / 255
    # reflections of the three checksum flames in the tray, and of everything on the table
    gy, gx = np.gradient(ndi.gaussian_filter(L, 6 * u))
    theta = (np.arctan2(gy, gx) + np.pi / 2).astype(np.float32)
    theta[np.broadcast_to(table, theta.shape)] = 0.0
    scale = np.ones((S, S), np.float32)
    cm = np.zeros((S, S), bool)
    for i, (x, yb) in enumerate(pos):
        cm[int(tops[i][1]):int(yb - DISH), int(x - CW * 0.58):int(x + CW * 0.58)] = True
        cm[int(yb - DISH - 10 * u):int(yb + 6 * u), int(x - CW * 0.92):int(x + CW * 0.92)] = True
        cm[int(tops[i][1] - 122 * u):int(tops[i][1]), int(x - 30 * u):int(x + 30 * u)] = True
    scale[cm] = 0.52
    for k in atoms:
        atoms[k] = np.array(atoms[k])
    atoms.update(jit=0.1, ht=1.3)
    return M, theta, scale, atoms, (dig, digits, C)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'math':
        dig, digits, C, chains = wots()
        print('message  ', MSG.decode()); print('sha256   ', dig)
        print('digits   ', ' '.join('%x' % x for x in digits[:64]))
        print('checksum  C = sum(15-d) =', C, '= 0x%03x' % C, ' -> candles', digits[64:])
        print('rings left:', sum(15 - x for x in digits), ' of', 67 * 15, ' burnt:', sum(digits))
        sig = [chains[i][digits[i]] for i in range(67)]; pk = [chains[i][15] for i in range(67)]
        print('verifies:', verify(MSG, sig, pk), '  other message:', verify(b"somebody can", sig, pk))
        # could this signature be burnt down into a signature of another message?  need d' >= d everywhere
        import itertools
        best = 0; tries = 2_000_000
        for t in range(tries):
            dg = hashlib.sha256(b"forgery %d" % t).digest()
            d2 = np.frombuffer(dg, np.uint8); d2 = np.stack([d2 >> 4, d2 & 15], 1).ravel()
            ok = int((d2 >= np.array(digits[:64])).sum())
            best = max(best, ok)
        p = np.prod([(16 - x) / 16 for x in digits[:64]])
        print(f'{tries} random messages: at most {best} of 64 message candles could be reached by burning;'
              f' chance all 64 can = {p:.3e}; and then the checksum would have to grow')
        sys.exit()
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
    out = sys.argv[2] if len(sys.argv) > 2 else 'proof_candles.png'
    M, theta, scale, atoms, info = build(S)
    bw = int(0.022 * S)
    M2, mask = dabs.seurat_border(M, bw)
    im = dabs.paint(M2, theta, scale, size=13.0 * S / 4096, seed=9, atoms=[atoms], jit_theta=0.25, tone=(0.20, 0.15, 0.36), under=0.85)
    Image.fromarray(im).save(out)
    print('saved', out)
