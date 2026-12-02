"""Two Knots on Every Bowl — Szulkin's way of filling space with circles (of unequal sizes).
A chain of unit rings lies in a plane, centres 4 apart on a line, the first one passing through
the origin.  Every sphere about the origin meets the chain in exactly two points; a sphere with two
points removed is combed into circles (planes through the line where the two tangent planes meet).
Here: twelve spheres, lower halves only, wound with thread along those circles; brass rings; red knots.
usage: python3 bowls.py SIZE SS out.png"""
import sys, math, numpy as np
from numba import njit, prange
from PIL import Image

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
SS = int(sys.argv[2]) if len(sys.argv) > 2 else 1
OUT = sys.argv[3] if len(sys.argv) > 3 else 'bowls_proof.png'
NB = 12; DR = 0.5; R0 = 0.25; TH = 0.030
ZG = -6.05
def hexc(h): return np.array([int(h[i:i+2], 16)/255 for i in (1, 3, 5)])**2.2
FAM_BASE = np.array([hexc(c) for c in ['#f2e7cc', '#2a8c96', '#5b4a9a']])
FAM_ALT  = np.array([hexc(c) for c in ['#e9b6a0', '#a8dcc0', '#c9bdf0']])
RED = hexc('#d8321f')

@njit(cache=True)
def hash1(i, j):
    x = math.sin(i*127.1 + j*311.7)*43758.5453
    return x - math.floor(x)

@njit(cache=True)
def ring_of(rho):
    """centre c of the chain ring that the sphere of radius rho meets (rho not an even integer)"""
    k = math.floor(rho/2.0)          # rho in (2k, 2k+2)
    if k % 2 == 0: return 2.0*k + 1.0      # ring spanning [2k, 2k+2] on the positive side
    return -(2.0*k + 1.0)

@njit(cache=True)
def knots(rho):
    c = ring_of(rho)
    m = (rho*rho + c*c - 1.0)/(2.0*c)
    h = math.sqrt(max(0.0, rho*rho - m*m))
    x0 = rho*rho/m
    return c, m, h, x0

@njit(cache=True)
def sdf(x, y, z):
    r = math.sqrt(x*x + y*y + z*z)
    j = int(round((r - R0)/DR))
    if j < 0: j = 0
    if j > NB - 1: j = NB - 1
    best = 1e9; bid = -1
    for jj in range(max(0, j - 1), min(NB, j + 2)):
        rho = R0 + DR*jj
        d = max(abs(r - rho) - TH, z)
        if d < best: best = d; bid = jj
        c, m, h, x0 = knots(rho)
        d = math.sqrt((x - m)**2 + (abs(y) - h)**2 + z*z) - 0.105
        if d < best: best = d; bid = 100
    # brass rings
    for c in (1.0, -3.0, 5.0):
        q = math.hypot(math.hypot(x - c, y) - 1.0, z - 0.045) - 0.055
        if q < best: best = q; bid = 200
    return best, bid

@njit(cache=True)
def sdf0(x, y, z):
    d, i = sdf(x, y, z); return d

@njit(cache=True)
def shadow(px, py, pz, lx, ly, lz, kk):
    t = 0.03; res = 1.0
    for i in range(120):
        d = sdf0(px + lx*t, py + ly*t, pz + lz*t)
        if d < 0.001: return 0.0
        res = min(res, kk*d/t)
        t += max(d*0.8, 0.02)
        if t > 16.0 or pz + lz*t > 0.3: break
    return res

@njit(cache=True)
def ao(px, py, pz, nx, ny, nz):
    s = 0.0; w = 1.0; tot = 0.0
    for i in range(1, 6):
        h = 0.05*i*i*0.55 + 0.02
        d = sdf0(px + nx*h, py + ny*h, pz + nz*h)
        s += w*min(1.0, max(0.0, d/h)); tot += w; w *= 0.75
    return s/tot

@njit(cache=True)
def linen(x, y):
    f = 26.0
    a = math.sin(x*f*math.pi); b = math.sin(y*f*math.pi)
    ix = math.floor(x*f); iy = math.floor(y*f)
    over = ((ix + iy) % 2) == 0
    t = (0.5 + 0.5*abs(b)) if over else (0.5 + 0.5*abs(a))
    n = hash1(ix*0.37, iy*1.91) if over else hash1(ix, math.floor(y*f*0.11))
    return 0.70 + 0.30*t + 0.16*(n - 0.5)

@njit(cache=True)
def shade(px, py, pz, bid, rdx, rdy, rdz, FB, FA, RED, L, L2):
    e = 0.001
    nx = sdf0(px + e, py, pz) - sdf0(px - e, py, pz)
    ny = sdf0(px, py + e, pz) - sdf0(px, py - e, pz)
    nz = sdf0(px, py, pz + e) - sdf0(px, py, pz - e)
    nn = math.sqrt(nx*nx + ny*ny + nz*nz) + 1e-12
    nx /= nn; ny /= nn; nz /= nn
    col0 = 0.0; col1 = 0.0; col2 = 0.0
    Tx = 1.0; Ty = 0.0; Tz = 0.0; sheen = 0.0; groove = 1.0; metal = False
    if bid == 100:
        col0 = RED[0]; col1 = RED[1]; col2 = RED[2]; sheen = 0.5
        Tx = -ny; Ty = nx; Tz = 0.0
    elif bid == 200:
        col0 = 0.95; col1 = 0.64; col2 = 0.22; metal = True
    else:
        rho = R0 + DR*bid
        c, m, h, x0 = knots(rho)
        fam = int(math.floor(rho/2.0)) % 3
        r = math.sqrt(px*px + py*py + pz*pz)
        if pz > -0.004 and nz > 0.7:
            # the cut rim
            col0 = FB[fam, 0]*0.55; col1 = FB[fam, 1]*0.55; col2 = FB[fam, 2]*0.55
        else:
            sg = 1.0 if x0 > 0 else -1.0
            psi = math.atan2(py, sg*(x0 - px))
            pmax = math.asin(min(1.0, rho/abs(x0)))
            N = max(14, int(round(2.0*rho/0.024)))
            f = (psi/pmax*0.5 + 0.5)*N
            idx = math.floor(f); s = 2*(f - idx) - 1
            # tangent of the circle: plane normal x sphere normal
            pnx = -math.sin(psi)*sg*(-1.0); pny = math.cos(psi); 
            # plane contains vertical axis and direction (-sg*cos psi, sin psi): normal = (sin psi, sg*cos psi, 0)
            pnx = math.sin(psi); pny = sg*math.cos(psi)
            sx = px/r; sy = py/r; sz = pz/r
            Tx = pny*sz; Ty = -pnx*sz; Tz = pnx*sy - pny*sx
            tn = math.sqrt(Tx*Tx + Ty*Ty + Tz*Tz) + 1e-9; Tx /= tn; Ty /= tn; Tz /= tn
            Bx = ny*Tz - nz*Ty; By = nz*Tx - nx*Tz; Bz = nx*Ty - ny*Tx
            sq = math.sqrt(max(0.0, 1 - 0.80*s*s))
            nx = nx*sq + Bx*s*0.80; ny = ny*sq + By*s*0.80; nz = nz*sq + Bz*s*0.80
            nn = math.sqrt(nx*nx + ny*ny + nz*nz); nx /= nn; ny /= nn; nz /= nn
            groove = 1 - 0.60*s*s*s*s*s*s
            period = max(4, N//9)
            mm = idx % period
            hh = hash1(idx*1.0, bid*7.0)
            if mm < period*0.45:
                c0 = FA[fam, 0]; c1 = FA[fam, 1]; c2 = FA[fam, 2]
            else:
                c0 = FB[fam, 0]; c1 = FB[fam, 1]; c2 = FB[fam, 2]
            if mm == int(period*0.45) or mm == period - 1:
                c0 = 0.74; c1 = 0.40; c2 = 0.06
            jt = (0.86 + 0.28*hh)*(1.12 - 0.30*(((rho - R0)/DR) % 4)/3.0)
            col0 = c0*jt; col1 = c1*jt; col2 = c2*jt
            sheen = 1.0
    ndl = nx*L[0] + ny*L[1] + nz*L[2]
    sh = shadow(px + nx*0.006, py + ny*0.006, pz + nz*0.006, L[0], L[1], L[2], 10.0) if ndl > 0 else 0.0
    a = ao(px, py, pz, nx, ny, nz)
    ndl2 = max(0.0, nx*L2[0] + ny*L2[1] + nz*L2[2])
    dif = max(0.0, ndl*0.85 + 0.15)*sh
    sky = 0.5 + 0.5*nz
    k0 = 1.25*dif + 0.30*ndl2 + a*(0.30 + 0.24*sky)
    k1 = 1.18*dif + 0.30*ndl2 + a*(0.31 + 0.26*sky)
    k2 = 1.02*dif + 0.33*ndl2 + a*(0.34 + 0.32*sky)
    c0 = col0*k0*groove; c1 = col1*k1*groove; c2 = col2*k2*groove
    hx = L[0] - rdx; hy = L[1] - rdy; hz = L[2] - rdz
    hn = math.sqrt(hx*hx + hy*hy + hz*hz); hx /= hn; hy /= hn; hz /= hn
    if metal:
        # polished brass: a sky-and-room reflection
        dn = rdx*nx + rdy*ny + rdz*nz
        rx = rdx - 2*dn*nx; ry = rdy - 2*dn*ny; rz = rdz - 2*dn*nz
        env = 0.25 + 0.75*max(0.0, rz)**0.6 + 0.5*max(0.0, 1 - abs(rz*3.0 - 0.9))*max(0.0, -rx)
        nh = max(0.0, nx*hx + ny*hy + nz*hz)
        spec = nh**200*6.0*sh
        c0 = col0*(env*0.95*(0.5 + 0.5*a) + spec); c1 = col1*(env*0.95*(0.5 + 0.5*a) + spec); c2 = col2*(env*0.9*(0.5 + 0.5*a) + spec)
    elif sheen > 0:
        th_ = Tx*hx + Ty*hy + Tz*hz
        sp = math.sqrt(max(0.0, 1 - th_*th_))
        spec = (sp**90)*0.95*sh + (sp**14)*0.16*(0.4 + 0.6*sh)
        spec *= sheen*max(0.0, min(1.0, ndl*3 + 0.6))*(0.6 + 0.4*a)*groove
        c0 += spec*(0.55 + 0.45*col0**0.5); c1 += spec*(0.55 + 0.45*col1**0.5); c2 += spec*(0.55 + 0.45*col2**0.5)
    return c0, c1, c2

@njit(parallel=True, cache=True)
def render(W, SS, FB, FA, RED, cam, tgt, half, L, L2):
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
                    t = max(0.0, fn - 9.5); hit = False; bid = -1
                    for it in range(400):
                        px = cam[0] + dx*t; py = cam[1] + dy*t; pz = cam[2] + dz*t
                        d, bid = sdf(px, py, pz)
                        if d < 0.0008: hit = True; break
                        t += d*0.9
                        if t > tg: break
                    if hit and t < tg:
                        px = cam[0] + dx*t; py = cam[1] + dy*t; pz = cam[2] + dz*t
                        c0, c1, c2 = shade(px, py, pz, bid, dx, dy, dz, FB, FA, RED, L, L2)
                    else:
                        px = cam[0] + dx*tg; py = cam[1] + dy*tg; pz = ZG
                        sh = shadow(px, py, pz + 0.004, L[0], L[1], L[2], 5.0)
                        a = ao(px, py, pz, 0.0, 0.0, 1.0)
                        d = sdf0(px, py, pz)
                        contact = 1 - 0.5*math.exp(-d*d/0.25)
                        w = linen(px*0.92 + py*0.39, -px*0.39 + py*0.92)
                        lit = (0.30 + 0.70*sh)*(0.5 + 0.5*a)*contact
                        vg = 1 - 0.12*(px*px + py*py)/100.0
                        c0 = 0.040*w*vg*(lit + 0.03); c1 = 0.058*w*vg*(lit + 0.03); c2 = 0.150*w*vg*(lit + 0.04)
                    a0 += c0; a1 += c1; a2 += c2
            img[j, i, 0] = a0/(SS*SS); img[j, i, 1] = a1/(SS*SS); img[j, i, 2] = a2/(SS*SS)
    return img

def main():
    el = math.radians(57.0); az = math.radians(-90.0); D = 60.0
    tgt = np.array([0.5, 0.0, -2.1])
    cam = tgt + D*np.array([math.cos(el)*math.cos(az), math.cos(el)*math.sin(az), math.sin(el)])
    L = np.array([-0.60, -0.34, 0.72]); L /= np.linalg.norm(L)
    L2 = np.array([0.7, -0.5, 0.35]); L2 /= np.linalg.norm(L2)
    img = render(W, SS, FAM_BASE, FAM_ALT, RED, cam, tgt, 7.15, L, L2)
    x = img*1.18
    lum = x @ np.array([0.2126, 0.7152, 0.0722], np.float32)
    x = lum[..., None] + 1.22*(x - lum[..., None])
    x = np.clip(x, 0, None)
    x = x/(1 + x**3)**(1/3)
    x = np.clip(x, 0, 1)**(1/2.2)
    Image.fromarray((x*255 + 0.5).astype(np.uint8)).save(OUT)

main()
