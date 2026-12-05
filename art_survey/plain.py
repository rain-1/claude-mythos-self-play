"""Where the Hills Run Out -- a lattice with more and more noise added, seen from the air.

Ground height at a place = the probability density of (lattice point + Gaussian error),
divided by its average.  The error width s grows with distance from the camera:
    h(x) = 1 + sum over dual vectors w != 0 of exp(-pi s^2 |w|^2) cos(2 pi w.x)
Near: one peak per lattice point.  Middle: only the shortest dual vector survives, so the
land is parallel ridges.  Far: flat to one part in a million (the smoothing parameter).
A beacon stands on every lattice point all the way out.
Usage: python3 plain.py WIDTH out.png
"""
import sys, math
import numpy as np
from numba import njit, prange
from scipy import ndimage as ndi
from PIL import Image, ImageDraw

Wd = int(sys.argv[1]); OUT = sys.argv[2]
Ht = Wd * 9 // 16
K = Wd / 4096.0

# ---- the lattice
PHI = math.radians(27.0)
b1 = np.array([math.cos(PHI), math.sin(PHI)])
nrm = np.array([-math.sin(PHI), math.cos(PHI)])
ROW = 2.7
b2 = ROW * nrm + 0.37 * b1
B = np.array([b1, b2])
D = np.linalg.inv(B).T                      # dual basis (rows)
S0, LS, SMIN = 9.0, 9.0, 0.74


@njit(cache=True)
def sig(y):
    return max(SMIN, S0 * math.exp(-max(y, 0.0) / LS))

ws = []
for m1 in range(-12, 13):
    for m2 in range(-12, 13):
        if (m1, m2) > (0, 0):
            w = m1 * D[0] + m2 * D[1]
            if np.hypot(*w) * SMIN < 1.9:
                ws.append((w[0], w[1], w @ w))
WS = np.array(ws)
print(len(WS), "dual vectors; shortest", np.sqrt(WS[:, 2].min()), "next", np.sort(np.sqrt(WS[:, 2]))[1:4])
VSCALE = 0.36                                # world height of the average level
WATER = 0.20


@njit(cache=True, fastmath=True)
def height(x, y, WS):
    s = sig(y)
    ps2 = math.pi * s * s
    h = 1.0
    for k in range(WS.shape[0]):
        e = ps2 * WS[k, 2]
        if e < 16.0:
            h += 2.0 * math.exp(-e) * math.cos(2 * math.pi * (WS[k, 0] * x + WS[k, 1] * y))
    return h


# ---- a plan-view height grid, only for cast shadows
GX0, GX1, GY0, GY1, GR = -70.0, 70.0, 0.0, 110.0, 18.0
SUN = np.array([-0.80, -0.42, 0.43]); SUN /= np.linalg.norm(SUN)


@njit(parallel=True, cache=True, fastmath=True)
def plan(WS, nx, ny):
    G = np.zeros((ny, nx), np.float32)
    for j in prange(ny):
        for i in range(nx):
            G[j, i] = max(height(GX0 + i / GR, GY0 + j / GR, WS), WATER) * VSCALE
    return G


@njit(parallel=True, cache=True, fastmath=True)
def shadow(G, sun):
    ny, nx = G.shape
    out = np.ones((ny, nx), np.float32)
    hl = math.hypot(sun[0], sun[1])
    dx, dy = sun[0] / hl, sun[1] / hl
    rise = sun[2] / hl / GR
    for j in prange(ny):
        for i in range(nx):
            z0 = G[j, i]; best = 1.0
            for k in range(2, 260):
                x = i + dx * k; y = j + dy * k
                if x < 0 or y < 0 or x >= nx - 1 or y >= ny - 1: break
                zr = z0 + rise * k
                if zr > 10 * VSCALE: break
                g = G[int(y), int(x)]
                pen = (zr - g) / (rise * k) * 5.0
                if pen < best:
                    best = pen
                    if best <= 0: break
            out[j, i] = max(best, 0.0)
    return out


@njit(cache=True)
def bil(A, x, y):
    ny, nx = A.shape
    if x < 0: x = 0.0
    if y < 0: y = 0.0
    if x > nx - 1.001: x = nx - 1.001
    if y > ny - 1.001: y = ny - 1.001
    i = int(x); j = int(y); fx = x - i; fy = y - j
    return (A[j, i] * (1 - fx) + A[j, i + 1] * fx) * (1 - fy) + (A[j + 1, i] * (1 - fx) + A[j + 1, i + 1] * fx) * fy


@njit(cache=True)
def hash2(i, j):
    n = (i * 374761393 + j * 668265263) & 0x7fffffff
    n = ((n ^ (n >> 13)) * 1274126177) & 0x7fffffff
    return ((n ^ (n >> 16)) & 0xffff) / 65535.0


@njit(parallel=True, cache=True, fastmath=True)
def render(Wd, Ht, f, vh, camx, camy, camH, WS, SH, CL, NO, sun, Binv, FIELD):
    img = np.zeros((Ht, Wd, 3), np.float32)
    zbuf = np.full((Ht, Wd), 1e9, np.float32)
    haze = np.array([0.76, 0.85, 0.95], np.float32)
    for col in prange(Wd):
        ybuf = Ht
        z = 1.5
        while z < 2400.0 and ybuf > 0:
            x = camx + (col + 0.5 - Wd / 2) / f * z
            y = camy + z
            h = height(x, y, WS)
            wet = h < WATER
            hh = max(h, WATER)
            Z = hh * VSCALE
            v = int(vh + (camH - Z) * f / z)
            if v < ybuf:
                e = 0.004 * z + 0.01
                hx = (max(height(x + e, y, WS), WATER) - hh) / e * VSCALE
                hy = (max(height(x, y + e, WS), WATER) - hh) / e * VSCALE
                il = 1.0 / math.sqrt(hx * hx + hy * hy + 1.0)
                slope = 1.0 - il
                bx = bil(NO, (x * 61.0 + 40) % 1000.0, (y * 61.0) % 1000.0) - bil(NO, (x * 61.0 + 43) % 1000.0, (y * 61.0) % 1000.0)
                by = bil(NO, (x * 61.0 + 40) % 1000.0, (y * 61.0) % 1000.0) - bil(NO, (x * 61.0 + 40) % 1000.0, (y * 61.0 + 3) % 1000.0)
                ba = min(1.0, slope * 6.0) * 1.6
                hxb = hx + ba * bx; hyb = hy + ba * by
                ilb = 1.0 / math.sqrt(hxb * hxb + hyb * hyb + 1.0)
                lam = (-hxb * sun[0] - hyb * sun[1] + sun[2]) * ilb
                s = sig(y)
                nz = bil(NO, (x * 37.0) % 1000.0, (y * 37.0) % 1000.0)
                nz2 = bil(NO, (x * 5.1 + 300) % 1000.0, (y * 5.1 + 77) % 1000.0)
                # --- ground colour
                if wet:
                    dpt = min(1.0, (WATER - h) / WATER)
                    r, g, b = 0.20 - 0.08 * dpt, 0.50 - 0.14 * dpt, 0.66 - 0.10 * dpt
                    fr = min(1.0, 8.0 / z)                      # more sky reflection at grazing angles
                    r = r * fr + 0.62 * (1 - fr); g = g * fr + 0.78 * (1 - fr); b = b * fr + 0.90 * (1 - fr)
                    lam = sun[2] + 0.03 * nz
                else:
                    t = min(1.0, max(0.0, (h - WATER) / 1.1))
                    r = 0.36 + 0.20 * t; g = 0.60 - 0.02 * t; b = 0.26 + 0.02 * t       # meadow
                    r += 0.05 * nz2; g += 0.05 * nz2
                    # fields: one fundamental parallelogram each, where the land is flat enough to plough
                    fw = min(1.0, max(0.0, (s - 1.7) / 0.9)) * min(1.0, max(0.0, 1.0 - slope * 60.0))
                    tx0 = bil(NO, (x * 211.0) % 1000.0, (y * 211.0 + 500) % 1000.0)
                    if fw > 0:
                        u1 = Binv[0, 0] * x + Binv[1, 0] * y
                        u2 = Binv[0, 1] * x + Binv[1, 1] * y
                        i1 = math.floor(u1); i2 = math.floor(u2)
                        q = int(hash2(i1, i2) * 7.999)
                        fr1 = u1 - i1; fr2 = u2 - i2
                        edge = min(min(fr1, 1 - fr1) * 1.0, min(fr2, 1 - fr2) * 2.7)
                        furrow = 0.5 + 0.5 * math.sin(fr2 * 2.7 * 2 * math.pi * 9.0)
                        fr_, fg_, fb_ = FIELD[q, 0], FIELD[q, 1], FIELD[q, 2]
                        kf = 0.90 + 0.05 * furrow + 0.10 * nz + 0.08 * nz2
                        fr_ *= kf; fg_ *= kf; fb_ *= kf
                        if edge < 0.022 + 0.012 * tx0:                            # hedges
                            fr_, fg_, fb_ = 0.16 + 0.05 * tx0, 0.33 + 0.08 * tx0, 0.15
                        r = r * (1 - fw) + fr_ * fw; g = g * (1 - fw) + fg_ * fw; b = b * (1 - fw) + fb_ * fw
                    # forest on the lower slopes of the mountains
                    fo = min(1.0, max(0.0, (slope - 0.05) / 0.08)) * min(1.0, max(0.0, (2.2 - h + 0.7 * nz2) / 0.4)) * min(1.0, max(0.0, (h - WATER - 0.05) / 0.1))
                    tx = bil(NO, (x * 211.0) % 1000.0, (y * 211.0 + 500) % 1000.0)
                    
                    r = r * (1 - fo) + (0.13 + 0.07 * tx) * fo; g = g * (1 - fo) + (0.33 + 0.12 * tx) * fo; b = b * (1 - fo) + (0.17 + 0.05 * tx) * fo
                    # rock on steep ground, snow up high
                    rk = min(1.0, max(0.0, (slope - 0.24 + 0.10 * nz2) / 0.14)) * min(1.0, max(0.0, (h - 1.9 + 0.6 * nz2) / 0.5))
                    strata = 0.5 + 0.5 * math.sin(h * 23.0 + 3.0 * nz2)
                    gr = 0.50 + 0.12 * nz + 0.07 * strata
                    r = r * (1 - rk) + (gr + 0.10) * rk; g = g * (1 - rk) + (gr + 0.03) * rk; b = b * (1 - rk) + (gr - 0.05) * rk
                    sn = min(1.0, max(0.0, (h - 3.1 + 0.8 * nz2) / 0.25))
                    r = r * (1 - sn) + 0.97 * sn; g = g * (1 - sn) + 0.98 * sn; b = b * (1 - sn) + 1.0 * sn
                    # beach
                    if h < WATER + 0.035:
                        r, g, b = 0.84, 0.80, 0.62
                # --- light
                shd = bil(SH, (x - GX0) * GR, (y - GY0) * GR) if (y < GY1 - 1 and abs(x) < GX1 - 1) else 1.0
                cl = bil(CL, (x * 6.0 + 4000) % 1000.0, (y * 6.0) % 1000.0)
                sunl = min(max(lam, 0.0) / sun[2], 1.45) * min(shd, 1.0) * cl
                amb = 0.50 + 0.10 * il
                lr = amb * 0.80 + sunl * 0.66; lg = amb * 0.90 + sunl * 0.62; lb = amb * 1.12 + sunl * 0.52
                r *= lr; g *= lg; b *= lb
                hz = 1.0 - math.exp(-max(z - 8.0, 0.0) / 60.0)
                r = r * (1 - hz) + haze[0] * hz; g = g * (1 - hz) + haze[1] * hz; b = b * (1 - hz) + haze[2] * hz
                v0 = max(v, 0)
                for vv in range(v0, ybuf):
                    img[vv, col, 0] = r; img[vv, col, 1] = g; img[vv, col, 2] = b
                    zbuf[vv, col] = z
                ybuf = v0
            z += max(0.00035 * z, 0.002)
    return img, zbuf


def fbm_tile(n, seed, base=8, octaves=6, pers=0.55):
    r = np.random.default_rng(seed); out = np.zeros((n, n), np.float32); amp = 1; tot = 0
    for o in range(octaves):
        m = base * 2 ** o
        g = r.standard_normal((m, m)).astype(np.float32)
        g = np.pad(g, ((0, 3), (0, 3)), mode="wrap")
        out += amp * ndi.zoom(g, n / m, order=3)[:n, :n]; tot += amp; amp *= pers
    return out / tot


nx = int((GX1 - GX0) * GR); ny = int((GY1 - GY0) * GR)
G = plan(WS, nx, ny)
SH = shadow(G, SUN)
SH = ndi.gaussian_filter(SH, 1.0)
NO = np.pad(fbm_tile(1000, 3, 8, 6, 0.7), ((0, 1), (0, 1)), mode="wrap")
c = fbm_tile(1000, 4, 4, 4, 0.5)
c = (c - c.mean()) / c.std()
CL = np.pad(1.0 - 0.22 * np.clip((c - 0.35) * 2.0, 0, 1), ((0, 1), (0, 1)), mode="wrap").astype(np.float32)
FIELD = np.array([[0.56, 0.72, 0.30], [0.80, 0.78, 0.30], [0.93, 0.83, 0.22], [0.44, 0.63, 0.28], [0.70, 0.56, 0.36],
                  [0.62, 0.76, 0.40], [0.86, 0.74, 0.44], [0.50, 0.68, 0.34]], np.float32)
f = 1.25 * Wd; vh = 0.33 * Ht; camx, camy, camH = 1.3, -8.5, 4.6
img, zbuf = render(Wd, Ht, f, vh, camx, camy, camH, WS, SH, CL, NO, SUN, np.linalg.inv(B), FIELD)

# ---- sky with fair-weather cumulus
vv, uu = np.mgrid[0:Ht, 0:Wd].astype(np.float32)
t = np.clip(vv / vh, 0, 1.2)
sky = np.stack([0.30 + 0.50 * t ** 1.6, 0.52 + 0.35 * t ** 1.5, 0.84 + 0.09 * t], -1)
el = np.clip((vh - vv) / Ht, 0.002, 1)                 # elevation above the horizon
sc = 0.22 + 2.4 * el                                    # clouds get smaller toward the horizon
cn = fbm_tile(1000, 9, 4, 6, 0.55); cn = (cn - cn.mean()) / cn.std()
cu = (uu - Wd / 2) / Wd / sc * 300 + 500; cv = np.log(el) * 150 + 800
cs = ndi.map_coordinates(cn, [cv % 1000, cu % 1000], order=1, mode="wrap")
dens = np.clip((cs - 0.15) * 2.0, 0, 1) * np.clip(el / 0.02, 0, 1)
cs2 = ndi.map_coordinates(cn, [(cv - 9) % 1000, (cu + 9) % 1000], order=1, mode="wrap")
lit = np.clip(0.86 + 0.35 * (cs2 - cs), 0.62, 1.0)
cloud = np.stack([lit * 1.0, lit * 0.99, lit * 0.99 + 0.01], -1)
sky = sky * (1 - dens[..., None]) + cloud * dens[..., None]
mask = (zbuf > 1e8)[..., None]
img = np.where(mask, sky, img)

im = Image.fromarray((np.clip(img, 0, 1) ** (1 / 1.06) * 255).astype(np.uint8))
dr = ImageDraw.Draw(im, "RGBA")

# ---- a beacon on every lattice point
pts = []
for i in range(-700, 700):
    for j in range(-60, 330):
        p = i * b1 + j * b2
        z = p[1] - camy
        if z < 1.6 or z > 420: continue
        u = Wd / 2 + (p[0] - camx) * f / z
        if u < -20 or u > Wd + 20: continue
        pts.append((z, u, p[0], p[1]))
pts.sort(reverse=True)
nb = 0
for z, u, x, y in pts:
    hh = max(height(x, y, WS), WATER) * VSCALE
    v = vh + (camH - hh) * f / z
    ui, vi = int(u), int(v) - 1
    if not (0 <= ui < Wd and 0 <= vi < Ht): continue
    if zbuf[vi, ui] < z * 0.985 - 0.2: continue
    hzf = math.exp(-max(z - 8.0, 0.0) / 60.0)
    hp = 0.14 * f / z; wp = max(0.022 * f / z, 0.8)
    if hp < 2.2:
        dr.point([u, v - 1], fill=(250, 248, 240, int(120 * hzf))); nb += 1
        continue
    a = int(255 * (0.25 + 0.75 * hzf))
    # shadow on the ground, then the white post and its red cap
    dr.line([u, v, u + 1.5 * hp, v - 0.14 * hp], fill=(30, 40, 50, int(90 * hzf)), width=max(1, int(wp)))
    dr.rectangle([u - wp / 2, v - hp, u + wp / 2, v], fill=(250, 248, 240, a))
    if hp > 5: dr.rectangle([u - wp / 2, v - hp, u + wp / 2, v - 0.72 * hp], fill=(214, 52, 40, a))
    nb += 1
print("beacons drawn:", nb)
im.convert("RGB").save(OUT)
print("saved", OUT)
