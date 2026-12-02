"""The Fat Ring — a silk-wound ring in which every thread is a circle of the same size as the ring.
Open horn-torus body around a unit circle = disjoint union of unit circles (Villarceau circles of the
tori dist = t).  Sphere-traced, cut away so that seven nested shells and the red core show.
usage: python3 ring.py SIZE SS out.png"""
import sys, math, numpy as np
from numba import njit, prange
from PIL import Image

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
SS = int(sys.argv[2]) if len(sys.argv) > 2 else 1
OUT = sys.argv[3] if len(sys.argv) > 3 else 'ring_proof.png'

TS = np.array([0.16, 0.29, 0.42, 0.55, 0.68, 0.81, 0.94])
K = len(TS)
RC = 0.023                                   # core cord radius
B_FACE = math.radians(-34.0)                 # the flat face: all shells end here
GAPS = np.radians(np.array([30., 46., 62., 78., 95., 113., 132.]))   # shell k is missing on (B-gap_k, B)
THW = 0.0235
NT = np.round(2*np.pi*TS/THW).astype(np.int64)
ZG = -0.955                                  # cloth plane
_u = np.linspace(0, 1, 40)
_u = np.linspace(0, 1, 60)
TAIL = np.stack([1.05 - 0.42*np.sin(_u*2.6) + 1.75*_u**1.6, -2.02 - 0.26*np.sin(_u*3.1) - 0.95*_u**2 + 0.10*np.sin(_u*7.0)*_u], 1)
def hexc(h): return np.array([int(h[i:i+2], 16)/255 for i in (1, 3, 5)])**2.2
BASE = np.array([hexc(c) for c in ['#cfc3ea', '#6a4a93', '#e3b23f', '#f3ead0', '#8fcaa8', '#1f7f8a', '#232f5e']])
ALT  = np.array([hexc(c) for c in ['#f4effb', '#9a78c4', '#f6dc86', '#e3b23f', '#f3ead0', '#8fcaa8', '#1f7f8a']])
RED = hexc('#d8321f')

@njit(cache=True)
def hash1(i, j):
    x = math.sin(i*127.1 + j*311.7)*43758.5453
    return x - math.floor(x)

@njit(cache=True)
def halfplane(x, y, phi):
    c = math.cos(phi); s = math.sin(phi)
    if x*c + y*s >= 0: return abs(-x*s + y*c)
    return math.hypot(x, y)

@njit(cache=True)
def angdiff(a, b):
    d = (a - b) % (2*math.pi)
    return d

@njit(cache=True)
def sdf(x, y, z, TS, GAPS):
    """returns (d, id): id 0 = core cord, 1..K = shell"""
    rho = math.hypot(x, y); q = math.hypot(rho - 1.0, z)
    u = math.atan2(y, x)
    best = q - RC; bid = 0
    dB = halfplane(x, y, B_FACE)
    back = (B_FACE - u) % (2*math.pi)         # how far clockwise from the flat face
    for k in range(TS.shape[0]):
        dA = halfplane(x, y, B_FACE - GAPS[k])
        w = min(dA, dB)
        if back >= GAPS[k]: w = -w
        d = max(q - TS[k], w)
        if d < best: best = d; bid = k + 1
    # a needle on the cloth
    ax = 1.05; ay = -2.02; bx = 2.10; by = -1.50
    ex = bx - ax; ey = by - ay
    h = ((x - ax)*ex + (y - ay)*ey)/(ex*ex + ey*ey)
    h = min(1.0, max(0.0, h))
    rr = 0.0095*(0.25 + 0.75*min(1.0, (1 - h)*5.0)) if h > 0.5 else 0.0095
    dn = math.sqrt((x - ax - ex*h)**2 + (y - ay - ey*h)**2 + (z - (ZG + 0.010))**2) - rr
    if dn < best: best = dn; bid = 99
    bd = max(0.55 - x, y + 1.55, z - ZG - 0.05)
    if bd < 0.5:
        for i in range(TAIL.shape[0] - 1):
            ax = TAIL[i, 0]; ay = TAIL[i, 1]; ex = TAIL[i + 1, 0] - ax; ey = TAIL[i + 1, 1] - ay
            h = ((x - ax)*ex + (y - ay)*ey)/(ex*ex + ey*ey)
            h = min(1.0, max(0.0, h))
            dn = math.sqrt((x - ax - ex*h)**2 + (y - ay - ey*h)**2 + (z - (ZG + 0.008))**2) - 0.0075
            if dn < best: best = dn; bid = 98
    else:
        dn = bd
        if dn < best: best = dn
    return best, bid

@njit(cache=True)
def sdf0(x, y, z, TS, GAPS):
    d, i = sdf(x, y, z, TS, GAPS); return d

@njit(cache=True)
def shadow(px, py, pz, lx, ly, lz, TS, GAPS, kk):
    t = 0.02; res = 1.0
    for i in range(90):
        d = sdf0(px + lx*t, py + ly*t, pz + lz*t, TS, GAPS)
        if d < 0.0008: return 0.0
        res = min(res, kk*d/t)
        t += max(d*0.8, 0.012)
        if t > 6.0: break
    return res

@njit(cache=True)
def ao(px, py, pz, nx, ny, nz, TS, GAPS):
    s = 0.0; w = 1.0; tot = 0.0
    for i in range(1, 6):
        h = 0.03*i*i*0.55 + 0.01
        d = sdf0(px + nx*h, py + ny*h, pz + nz*h, TS, GAPS)
        s += w*min(1.0, max(0.0, d/h)); tot += w; w *= 0.72
    return s/tot

@njit(cache=True)
def linen(x, y):
    f = 62.0
    a = math.sin(x*f*math.pi); b = math.sin(y*f*math.pi)
    ix = math.floor(x*f); iy = math.floor(y*f)
    over = ((ix + iy) % 2) == 0
    t = (0.5 + 0.5*abs(b)) if over else (0.5 + 0.5*abs(a))
    n = hash1(ix*0.37, iy*1.91)*0.5 + hash1(math.floor(x*f*0.13), iy)*0.5 if over else hash1(ix, math.floor(y*f*0.11))*0.6 + 0.2
    return 0.70 + 0.30*t + 0.16*(n - 0.5)

@njit(cache=True)
def shade(px, py, pz, bid, rdx, rdy, rdz, TS, GAPS, NT, BASE, ALT, RED, L, L2):
    e = 0.0006
    d0 = sdf0(px, py, pz, TS, GAPS)
    nx = sdf0(px + e, py, pz, TS, GAPS) - sdf0(px - e, py, pz, TS, GAPS)
    ny = sdf0(px, py + e, pz, TS, GAPS) - sdf0(px, py - e, pz, TS, GAPS)
    nz = sdf0(px, py, pz + e, TS, GAPS) - sdf0(px, py, pz - e, TS, GAPS)
    nn = math.sqrt(nx*nx + ny*ny + nz*nz) + 1e-12
    nx /= nn; ny /= nn; nz /= nn
    rho = math.hypot(px, py); q = math.hypot(rho - 1.0, pz)
    u = math.atan2(py, px); v = math.atan2(pz, rho - 1.0)
    cu = px/rho; su = py/rho
    # is this a tube surface or a cut face?
    tube = False
    if bid == 0 or bid >= 98: tube = True
    elif abs(q - TS[bid - 1]) < 0.0015: tube = True
    col0 = 0.0; col1 = 0.0; col2 = 0.0
    Tx = -su; Ty = cu; Tz = 0.0
    sheen = 0.0; groove = 1.0
    if bid == 98:
        col0 = RED[0]; col1 = RED[1]; col2 = RED[2]; sheen = 0.4
    elif bid == 99:
        col0 = 0.62; col1 = 0.64; col2 = 0.68
        Tx = 0.896; Ty = 0.444; Tz = 0.0; sheen = 2.2
    elif tube:
        t = RC if bid == 0 else TS[bid - 1]
        b = math.sqrt(max(1e-9, 1 - t*t))
        if bid == 0:
            # twisted cord: two plies
            f = (u*150.0 + v*2.0)/(2*math.pi)
            s = 2*(f - math.floor(f)) - 1
            col0 = RED[0]; col1 = RED[1]; col2 = RED[2]
            Tx = -su; Ty = cu; Tz = 0.0
            # ply direction tilts
            Bx = ny*Tz - nz*Ty; By = nz*Tx - nx*Tz; Bz = nx*Ty - ny*Tx
            Tx += 0.6*Bx; Ty += 0.6*By; Tz += 0.6*Bz
            groove = 1 - 0.55*s*s*s*s
            sheen = 0.5
        else:
            k = bid - 1
            U = math.atan2(t + math.cos(v), math.sin(v)*b)
            al = (u - U) % (2*math.pi)
            f = al*NT[k]/(2*math.pi)
            idx = math.floor(f); s = 2*(f - idx) - 1
            th = math.pi/2 - v
            # tangent of the Villarceau circle through this point
            tx0 = -math.sin(th)*b; ty0 = math.cos(th); tz0 = -math.sin(th)*t
            ca = math.cos(u - U); sa = math.sin(u - U)
            Tx = ca*tx0 - sa*ty0; Ty = sa*tx0 + ca*ty0; Tz = tz0
            Bx = ny*Tz - nz*Ty; By = nz*Tx - nx*Tz; Bz = nx*Ty - ny*Tx
            # round the thread
            sq = math.sqrt(max(0.0, 1 - 0.80*s*s))
            nx = nx*sq + Bx*s*0.80; ny = ny*sq + By*s*0.80; nz = nz*sq + Bz*s*0.80
            nn = math.sqrt(nx*nx + ny*ny + nz*nz); nx /= nn; ny /= nn; nz /= nn
            # ply twist along the thread
            tw = math.sin(th*760.0 + s*2.6 + 6.283*hash1(idx*3.0, k + 0.5))
            Tx += 0.30*tw*Bx; Ty += 0.30*tw*By; Tz += 0.30*tw*Bz
            groove = 1 - 0.62*s*s*s*s*s*s - 0.04*tw
            # pattern: diagonal bands, yubinuki fashion
            period = max(6, NT[k]//(3 + k))
            m = idx % period
            h = hash1(idx*1.0, k*7.0)
            if m < period*0.42:
                c0 = ALT[k, 0]; c1 = ALT[k, 1]; c2 = ALT[k, 2]
            else:
                c0 = BASE[k, 0]; c1 = BASE[k, 1]; c2 = BASE[k, 2]
            if m == int(period*0.42) or m == period - 1:      # a gold thread at each band edge
                c0 = 0.74; c1 = 0.40; c2 = 0.06
            j = 0.86 + 0.28*h
            col0 = c0*j; col1 = c1*j; col2 = c2*j
            sheen = 1.0
        tn = math.sqrt(Tx*Tx + Ty*Ty + Tz*Tz); Tx /= tn; Ty /= tn; Tz /= tn
    if not tube:
        # cut face: thread ends, in layers
        kk = 0
        for k in range(TS.shape[0]):
            if q <= TS[k] + 1e-4:
                kk = k; break
        t = TS[kk]; tin = TS[kk - 1] if kk > 0 else RC
        if q < RC*2.2:
            col0 = RED[0]*0.8; col1 = RED[1]*0.8; col2 = RED[2]*0.8
        else:
            lay = (t - q)/0.0235
            il = math.floor(lay); fl = lay - il
            tq = max(q, 0.03)
            b = math.sqrt(max(1e-9, 1 - tq*tq))
            U = math.atan2(tq + math.cos(v), math.sin(v)*b)
            nloc = max(8.0, round(2*math.pi*tq/0.0235))
            f = ((u - U) % (2*math.pi))*nloc/(2*math.pi) + 0.5*(il % 2)
            idx = math.floor(f); ff = f - idx
            dd = math.hypot(ff - 0.5, fl - 0.5)*2
            c0 = BASE[kk, 0]; c1 = BASE[kk, 1]; c2 = BASE[kk, 2]
            if il == 0 or q - tin < 0.012:
                c0 = ALT[kk, 0]; c1 = ALT[kk, 1]; c2 = ALT[kk, 2]
            g = 0.50 + 0.50*max(0.0, 1 - dd*dd)
            if dd > 1.0: g = 0.36
            j = 0.9 + 0.2*hash1(idx*1.0 + 3.3, il*5.0 + kk)
            col0 = c0*g*j; col1 = c1*g*j; col2 = c2*g*j
        sheen = 0.0
    # lighting
    ndl = nx*L[0] + ny*L[1] + nz*L[2]
    sh = shadow(px + nx*0.004, py + ny*0.004, pz + nz*0.004, L[0], L[1], L[2], TS, GAPS, 9.0) if ndl > 0 else 0.0
    a = ao(px, py, pz, nx, ny, nz, TS, GAPS)
    ndl2 = max(0.0, nx*L2[0] + ny*L2[1] + nz*L2[2])
    dif = max(0.0, ndl*0.85 + 0.15)*sh
    sky = 0.5 + 0.5*nz
    k0 = 1.25*dif + 0.30*ndl2 + a*(0.26 + 0.22*sky)
    k1 = 1.18*dif + 0.30*ndl2 + a*(0.27 + 0.24*sky)
    k2 = 1.02*dif + 0.33*ndl2 + a*(0.30 + 0.30*sky)
    c0 = col0*k0*groove; c1 = col1*k1*groove; c2 = col2*k2*groove
    if sheen > 0:
        hx = L[0] - rdx; hy = L[1] - rdy; hz = L[2] - rdz
        hn = math.sqrt(hx*hx + hy*hy + hz*hz); hx /= hn; hy /= hn; hz /= hn
        th_ = Tx*hx + Ty*hy + Tz*hz
        sp = math.sqrt(max(0.0, 1 - th_*th_))
        spec = (sp**90)*0.95*sh + (sp**14)*0.16*(0.4 + 0.6*sh)
        spec *= sheen*max(0.0, min(1.0, ndl*3 + 0.6))*(0.6 + 0.4*a)*groove
        c0 += spec*(0.55 + 0.45*col0**0.5); c1 += spec*(0.55 + 0.45*col1**0.5); c2 += spec*(0.55 + 0.45*col2**0.5)
    return c0, c1, c2

@njit(parallel=True, cache=True)
def render(W, SS, TS, GAPS, NT, BASE, ALT, RED, cam, tgt, half, L, L2):
    img = np.zeros((W, W, 3), np.float32)
    fx = tgt[0] - cam[0]; fy = tgt[1] - cam[1]; fz = tgt[2] - cam[2]
    fn = math.sqrt(fx*fx + fy*fy + fz*fz); fx /= fn; fy /= fn; fz /= fn
    rx = fy; ry = -fx; rz = 0.0
    rn = math.sqrt(rx*rx + ry*ry); rx /= rn; ry /= rn
    ux = ry*fz - rz*fy; uy = rz*fx - rx*fz; uz = rx*fy - ry*fx
    for j in prange(W):
        for i in range(W):
            a0 = 0.0; a1 = 0.0; a2 = 0.0
            for sj in range(SS):
                for si in range(SS):
                    sx = ((i + (si + 0.5)/SS)/W*2 - 1)*half
                    sy = (1 - (j + (sj + 0.5)/SS)/W*2)*half
                    dx = fx*fn + rx*sx + ux*sy; dy = fy*fn + ry*sx + uy*sy; dz = fz*fn + rz*sx + uz*sy
                    dn = math.sqrt(dx*dx + dy*dy + dz*dz); dx /= dn; dy /= dn; dz /= dn
                    tg = (ZG - cam[2])/dz if dz < 0 else 1e9
                    t = max(0.0, fn - 3.6); hit = False; bid = -1
                    for it in range(260):
                        px = cam[0] + dx*t; py = cam[1] + dy*t; pz = cam[2] + dz*t
                        d, bid = sdf(px, py, pz, TS, GAPS)
                        if d < 0.00035: hit = True; break
                        t += d*0.92
                        if t > tg or t > fn + 4.0: break
                    if hit and t < tg:
                        px = cam[0] + dx*t; py = cam[1] + dy*t; pz = cam[2] + dz*t
                        c0, c1, c2 = shade(px, py, pz, bid, dx, dy, dz, TS, GAPS, NT, BASE, ALT, RED, L, L2)
                    else:
                        px = cam[0] + dx*tg; py = cam[1] + dy*tg; pz = ZG
                        sh = shadow(px, py, pz + 0.002, L[0], L[1], L[2], TS, GAPS, 5.0)
                        a = ao(px, py, pz, 0.0, 0.0, 1.0, TS, GAPS)
                        d = sdf0(px, py, pz, TS, GAPS)
                        contact = 1 - 0.45*math.exp(-d*d/0.012)
                        w = linen(px*0.92 + py*0.39, -px*0.39 + py*0.92)
                        lit = (0.30 + 0.70*sh)*(0.50 + 0.50*a)*contact
                        vg = (1 - 0.10*(px*px + py*py)/9.0)*(1 + 0.035*math.sin(px*1.3 + py*0.7 + 1.0) + 0.025*math.sin(px*0.6 - py*1.9))
                        c0 = 0.60*w*vg*(lit*1.04 + 0.01); c1 = 0.50*w*vg*(lit + 0.02); c2 = 0.37*w*vg*(lit*0.95 + 0.06)
                    a0 += c0; a1 += c1; a2 += c2
            img[j, i, 0] = a0/(SS*SS); img[j, i, 1] = a1/(SS*SS); img[j, i, 2] = a2/(SS*SS)
    return img

def main():
    el = math.radians(47.0); az = math.radians(-97.0); D = 15.0
    tgt = np.array([0.14, -0.22, -0.38])
    cam = tgt + D*np.array([math.cos(el)*math.cos(az), math.cos(el)*math.sin(az), math.sin(el)])
    L = np.array([-0.62, -0.30, 0.72]); L /= np.linalg.norm(L)
    L2 = np.array([0.7, -0.5, 0.35]); L2 /= np.linalg.norm(L2)
    img = render(W, SS, TS, GAPS, NT, BASE, ALT, RED, cam, tgt, 2.50, L, L2)
    np.save(OUT.replace('.png', '.npy'), img)
    x = img*1.18
    lum = x @ np.array([0.2126, 0.7152, 0.0722], np.float32)
    x = lum[..., None] + 1.22*(x - lum[..., None])          # a little more chroma
    x = np.clip(x, 0, None)
    x = x/(1 + x**3)**(1/3)                                  # soft shoulder
    x = np.clip(x, 0, 1)**(1/2.2)
    Image.fromarray((x*255 + 0.5).astype(np.uint8)).save(OUT)

main()
