"""Thirty-Seven Bangles, Every Two Linked — the fat ring thinned out to 37 of its circles.
One red core and 6 + 12 + 18 wire circles (rose gold, gold, silver) on the tori dist = 0.3, 0.6, 0.9; all have radius 1,
no two touch, every two are linked once.  Jeweller's photograph on dark velvet.
usage: python3 bangles.py SIZE SS out.png"""
import sys, math, numpy as np
from numba import njit, prange
from PIL import Image

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
SS = int(sys.argv[2]) if len(sys.argv) > 2 else 1
OUT = sys.argv[3] if len(sys.argv) > 3 else 'bangles_proof.png'
WR = 0.0152
SH = [(0.30, 6), (0.60, 12), (0.90, 18)]
C = [[0.0, 0.0, 0.0]]; E1 = [[1.0, 0, 0]]; E2 = [[0.0, 1, 0]]; SHELL = [0.0]
for t, n in SH:
    b = math.sqrt(1 - t*t)
    for i in range(n):
        al = 2*math.pi*(i + 0.5*(n == 12))/n
        ca, sa = math.cos(al), math.sin(al)
        rot = lambda v: [ca*v[0] - sa*v[1], sa*v[0] + ca*v[1], v[2]]
        C.append(rot([0, t, 0])); E1.append(rot([b, 0, t])); E2.append(rot([0, 1, 0])); SHELL.append(t)
C = np.array(C); E1 = np.array(E1); E2 = np.array(E2); SHELL = np.array(SHELL)
NRM = np.cross(E1, E2)
ZG = -0.90 - WR - 0.004

@njit(cache=True)
def sdf(x, y, z, C, E1, E2, NRM, SHELL):
    q = math.hypot(math.hypot(x, y) - 1.0, z)
    best = 1e9; bid = -1
    for k in range(C.shape[0]):
        lb = abs(q - SHELL[k]) - WR
        if lb >= best: continue
        dx = x - C[k, 0]; dy = y - C[k, 1]; dz = z - C[k, 2]
        h = dx*NRM[k, 0] + dy*NRM[k, 1] + dz*NRM[k, 2]
        u = dx*E1[k, 0] + dy*E1[k, 1] + dz*E1[k, 2]
        v = dx*E2[k, 0] + dy*E2[k, 1] + dz*E2[k, 2]
        d = math.hypot(math.hypot(u, v) - 1.0, h) - WR
        if d < best: best = d; bid = k
    return best, bid

@njit(cache=True)
def sdf0(x, y, z, C, E1, E2, NRM, SHELL):
    d, i = sdf(x, y, z, C, E1, E2, NRM, SHELL); return d

@njit(cache=True)
def env(rx, ry, rz):
    """a small studio: dark room, a big soft box overhead-left, a strip light right, warm floor bounce"""
    e = 0.035 + 0.05*max(0.0, rz)
    # overhead soft box
    if rz > 0.15:
        u = rx/rz; v = ry/rz
        bx = 1.0 - min(1.0, max(0.0, (abs(u + 0.55) - 0.75)/0.25))
        by = 1.0 - min(1.0, max(0.0, (abs(v + 0.25) - 0.55)/0.25))
        e += 2.6*bx*by
    # strip light on the right
    if rx > 0.2:
        u = ry/rx; v = rz/rx
        bx = 1.0 - min(1.0, max(0.0, (abs(u + 0.1) - 0.10)/0.06))
        by = 1.0 - min(1.0, max(0.0, (abs(v - 0.55) - 0.55)/0.2))
        e += 1.7*bx*by
    # back rim strip
    if ry > 0.2:
        u = rx/ry; v = rz/ry
        bx = 1.0 - min(1.0, max(0.0, (abs(u - 0.2) - 0.5)/0.2))
        by = 1.0 - min(1.0, max(0.0, (abs(v - 0.25) - 0.07)/0.05))
        e += 1.2*bx*by
    return e

@njit(cache=True)
def trace(ox, oy, oz, dx, dy, dz, tmax, C, E1, E2, NRM, SHELL):
    t = 0.0
    for it in range(320):
        d, bid = sdf(ox + dx*t, oy + dy*t, oz + dz*t, C, E1, E2, NRM, SHELL)
        if d < 0.00015: return t, bid
        t += d*0.95
        if t > tmax: break
    return -1.0, -1

@njit(cache=True)
def soft(px, py, pz, lx, ly, lz, kk, C, E1, E2, NRM, SHELL):
    t = 0.01; res = 1.0
    for i in range(80):
        d = sdf0(px + lx*t, py + ly*t, pz + lz*t, C, E1, E2, NRM, SHELL)
        if d < 0.0006: return 0.0
        res = min(res, kk*d/t)
        t += max(d*0.85, 0.01)
        if t > 5.0: break
    return res

@njit(cache=True)
def normal(px, py, pz, k, C, E1, E2, NRM, SHELL):
    """exact normal of wire k: away from the nearest point of its centre circle"""
    dx = px - C[k, 0]; dy = py - C[k, 1]; dz = pz - C[k, 2]
    u = dx*E1[k, 0] + dy*E1[k, 1] + dz*E1[k, 2]
    v = dx*E2[k, 0] + dy*E2[k, 1] + dz*E2[k, 2]
    r = math.hypot(u, v) + 1e-12
    qx = C[k, 0] + (u*E1[k, 0] + v*E2[k, 0])/r; qy = C[k, 1] + (u*E1[k, 1] + v*E2[k, 1])/r; qz = C[k, 2] + (u*E1[k, 2] + v*E2[k, 2])/r
    nx = px - qx; ny = py - qy; nz = pz - qz
    nn = math.sqrt(nx*nx + ny*ny + nz*nz) + 1e-12
    return nx/nn, ny/nn, nz/nn

@njit(cache=True)
def hash2(i, j):
    x = math.sin(i*127.1 + j*311.7)*43758.5453
    return x - math.floor(x)

@njit(cache=True)
def velvet(px, py, dx, dy, dz, L, C, E1, E2, NRM, SHELL):
    sh = soft(px, py, ZG + 0.002, L[0], L[1], L[2], 7.0, C, E1, E2, NRM, SHELL)
    d = sdf0(px, py, ZG, C, E1, E2, NRM, SHELL)
    occ = 1 - 0.55*math.exp(-d*d/0.02)
    # pile: grazing sheen, soft fold shading, fine grain
    fold = 0.5 + 0.5*math.sin(px*0.9 + 1.3*math.sin(py*0.7 + 0.5) + 0.4)
    fold2 = 0.5 + 0.5*math.sin(py*1.7 - px*0.6 + 2.0)
    g = hash2(math.floor(px*900.0), math.floor(py*900.0))
    sheen = (1 - abs(dz))**3
    base = (0.04 + 0.75*sh)*occ*(0.70 + 0.45*fold*fold2) + 0.012
    v = base*(0.86 + 0.28*g) + 0.25*sheen*(0.3 + 0.7*fold)*occ
    # reflections of gold in the pile: a faint warm glow near the wires
    glow = math.exp(-d/0.10)*0.06*sh
    return 0.016*v + glow*1.0, 0.024*v + glow*0.62, 0.085*v + glow*0.18

@njit(cache=True)
def metal_col(bid):
    if bid == 0: return 0.93, 0.10, 0.07
    if bid <= 6: return 1.0, 0.60, 0.46
    if bid <= 18: return 1.0, 0.76, 0.33
    return 0.93, 0.93, 0.95

@njit(parallel=True, cache=True)
def render(W, SS, C, E1, E2, NRM, SHELL, cam, tgt, half, L):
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
                    ox = cam[0] + dx*(fn - 3.4); oy = cam[1] + dy*(fn - 3.4); oz = cam[2] + dz*(fn - 3.4)
                    c0 = 0.0; c1 = 0.0; c2 = 0.0
                    w0 = 1.0; w1 = 1.0; w2 = 1.0
                    for bounce in range(4):
                        tg = (ZG - oz)/dz if dz < 0 else 1e9
                        t, bid = trace(ox, oy, oz, dx, dy, dz, min(tg, 8.0), C, E1, E2, NRM, SHELL)
                        if t < 0:
                            if tg < 1e8:
                                v0, v1, v2 = velvet(ox + dx*tg, oy + dy*tg, dx, dy, dz, L, C, E1, E2, NRM, SHELL)
                                c0 += w0*v0; c1 += w1*v1; c2 += w2*v2
                            else:
                                e = env(dx, dy, dz)
                                c0 += w0*e; c1 += w1*e*0.98; c2 += w2*e*0.95
                            break
                        px = ox + dx*t; py = oy + dy*t; pz = oz + dz*t
                        nx, ny, nz = normal(px, py, pz, bid, C, E1, E2, NRM, SHELL)
                        m0, m1, m2 = metal_col(bid)
                        cosi = -(dx*nx + dy*ny + dz*nz)
                        if cosi < 0: cosi = 0.0
                        fr = (1 - cosi)**5
                        w0 *= m0 + (1 - m0)*fr; w1 *= m1 + (1 - m1)*fr; w2 *= m2 + (1 - m2)*fr
                        # a little diffuse body so shadowed wire is not black
                        ndl = max(0.0, nx*L[0] + ny*L[1] + nz*L[2])
                        c0 += w0*0.05*ndl; c1 += w1*0.05*ndl; c2 += w2*0.05*ndl
                        dx = dx + 2*cosi*nx; dy = dy + 2*cosi*ny; dz = dz + 2*cosi*nz
                        ox = px + nx*0.002; oy = py + ny*0.002; oz = pz + nz*0.002
                    a0 += c0; a1 += c1; a2 += c2
            img[j, i, 0] = a0/(SS*SS); img[j, i, 1] = a1/(SS*SS); img[j, i, 2] = a2/(SS*SS)
    return img

def main():
    el = math.radians(40.0); az = math.radians(-108.0); D = 14.0
    tgt = np.array([0.0, -0.10, -0.42])
    cam = tgt + D*np.array([math.cos(el)*math.cos(az), math.cos(el)*math.sin(az), math.sin(el)])
    L = np.array([-0.45, -0.20, 0.87]); L /= np.linalg.norm(L)
    img = render(W, SS, C, E1, E2, NRM, SHELL, cam, tgt, 2.45, L)
    from scipy.ndimage import gaussian_filter
    hi = np.clip(img - 1.0, 0, None)
    glow = np.stack([gaussian_filter(hi[..., c], W/260) for c in range(3)], -1)*0.5 + np.stack([gaussian_filter(hi[..., c], W/60) for c in range(3)], -1)*0.25
    x = img + glow
    x = x/(1 + x**2.2)**(1/2.2)
    x = np.clip(x, 0, 1)**(1/2.2)
    Image.fromarray((x*255 + 0.5).astype(np.uint8)).save(OUT)

main()
