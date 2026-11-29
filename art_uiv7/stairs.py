"""A Town of Stairs — cut-paper hero.  The Laver table A_n as a place.
Cell (a, b) of the table is a paper block of height a*b.  Every street (row a) climbs by its own
flights to the same roof (2^n) and starts again; the number of steps in a flight is the period.
usage: python3 stairs.py W out.png [n=7] [yaw=38] [elev=33]
"""
import sys, json, math, numpy as np, numba as nb
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, __file__.rsplit('/', 1)[0] + '/math_laver')
import laver

W = int(sys.argv[1]); OUT = sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 7
YAW = float(sys.argv[4]) if len(sys.argv) > 4 else 38.0
ELEV = float(sys.argv[5]) if len(sys.argv) > 5 else 33.0
S = W / 1024.0; N = 1 << n
T = laver.full(n)                                   # T[a-1, b-1] = a*b
HS = (float(sys.argv[6]) if len(sys.argv) > 6 else 0.22)                                  # height of one unit, in cells
Hf = (T * HS).astype(np.float32)                    # heights
ZMAX = float(N * HS)

def noise(shape, sig, seed):
    r = np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r = gaussian_filter(r, sig, mode='wrap'); return r / r.std()
def hexc(s): return np.array([int(s[i:i + 2], 16) for i in (1, 3, 5)], np.float32) / 255
INK = dict(night=hexc('#0d1230'), deep=hexc('#151c46'), ind=hexc('#232d66'), dusk=hexc('#4a4a86'), mauve=hexc('#8a6f9c'),
           rose=hexc('#d79a9a'), peach=hexc('#f0c3a0'), cream=hexc('#f6ecd2'), red=hexc('#d8362b'), mat=hexc('#efe6d0'),
           pencil=hexc('#4b4a55'), slate=hexc('#6f7aa8'), pale=hexc('#c9c6d8'), amber=hexc('#f0a94e'), gold=hexc('#f7d98a'))
SHEET = np.array([hexc(c) for c in ('#161d4a', '#232d66', '#39407f', '#535596', '#74649f', '#8a6fa6', '#bd8aa6', '#dba3a0', '#ecbba0', '#f3cfae')])

@nb.njit(cache=True)
def cast1(ox, oy, oz, dx, dy, dz, H, N, zmax, skip):
    """returns kind (0 none, 1 top, 2 wall facing x, 3 wall facing y), i (row), j (col), t"""
    tmin = 0.0; tmax = 1e30; ax = -1
    if dx != 0.0:
        t1 = (0.0 - ox) / dx; t2 = (N - ox) / dx
        if t1 > t2: t1, t2 = t2, t1
        if t1 > tmin: tmin = t1; ax = 0
        if t2 < tmax: tmax = t2
    elif ox < 0 or ox > N: return 0, 0, 0, 0.0
    if dy != 0.0:
        t1 = (0.0 - oy) / dy; t2 = (N - oy) / dy
        if t1 > t2: t1, t2 = t2, t1
        if t1 > tmin: tmin = t1; ax = 1
        if t2 < tmax: tmax = t2
    elif oy < 0 or oy > N: return 0, 0, 0, 0.0
    if tmin >= tmax: return 0, 0, 0, 0.0
    t = tmin
    x = ox + dx * (t + 1e-6); y = oy + dy * (t + 1e-6)
    j = min(max(int(math.floor(x)), 0), N - 1); i = min(max(int(math.floor(y)), 0), N - 1)
    sx = 1 if dx > 0 else -1; sy = 1 if dy > 0 else -1
    tdx = abs(1.0 / dx) if dx != 0 else 1e30; tdy = abs(1.0 / dy) if dy != 0 else 1e30
    tnx = ((j + (1 if dx > 0 else 0)) - ox) / dx if dx != 0 else 1e30
    tny = ((i + (1 if dy > 0 else 0)) - oy) / dy if dy != 0 else 1e30
    first = True
    while True:
        h = H[i, j]
        ze = oz + dz * t
        tn = min(tnx, tny)
        zx = oz + dz * tn
        if not (first and skip):
            if ze <= h:
                if ze >= 0.0 and ax >= 0:
                    return 2 + ax, i, j, t
                if ax < 0:                     # started inside a block
                    return 1, i, j, t
            elif zx <= h:
                return 1, i, j, (h - oz) / dz
        first = False
        if dz > 0 and zx > zmax: return 0, 0, 0, 0.0
        if tnx < tny:
            t = tnx; tnx += tdx; j += sx; ax = 0
        else:
            t = tny; tny += tdy; i += sy; ax = 1
        if i < 0 or i >= N or j < 0 or j >= N: return 0, 0, 0, 0.0

@nb.njit(parallel=True, cache=True)
def cast(OX, OY, OZ, dx, dy, dz, H, N, zmax, skip):
    n_ = OX.size
    K = np.zeros(n_, np.int8); I = np.zeros(n_, np.int32); J = np.zeros(n_, np.int32); Tt = np.zeros(n_, np.float32)
    for k in nb.prange(n_):
        a, b, c, d = cast1(OX[k], OY[k], OZ[k], dx, dy, dz, H, N, zmax, skip)
        K[k] = a; I[k] = b; J[k] = c; Tt[k] = d
    return K, I, J, Tt

# ---------- frame ----------
M = int(0.085 * W); MB = int(0.150 * W)
x0, x1, y0, y1 = M, W - M, M, W - MB; ww = x1 - x0; wh = y1 - y0
yy, xx = np.mgrid[0:W, 0:W].astype(np.float32)
inwin = (xx >= x0) & (xx < x1) & (yy >= y0) & (yy < y1)

# ---------- camera (orthographic) ----------
yaw = math.radians(YAW); el = math.radians(ELEV)
# camera sits in front (y<0) and to the right (x>N) for yaw>0, looks toward +y
d = np.array([-math.sin(yaw) * math.cos(el), math.cos(yaw) * math.cos(el), -math.sin(el)])
u = np.array([math.cos(yaw), math.sin(yaw), 0.0])                 # screen right
v = np.cross(u, d); v = v / np.linalg.norm(v)                     # screen up
if v[2] < 0: v = -v
corners = np.array([[x, y, z] for x in (0, N) for y in (0, N) for z in (0, ZMAX)], float)
cu = corners @ u; cv = corners @ v
SC = min(0.90 * ww / np.ptp(cu), 0.70 * wh / np.ptp(cv))          # px per cell
ucen = (cu.max() + cu.min()) / 2; vcen = (cv.max() + cv.min()) / 2
if len(sys.argv) > 7:                                             # close view: cells across the window, focus point (b, a, z)
    SC = ww / float(sys.argv[7]); foc = np.array([float(sys.argv[8]), float(sys.argv[9]), float(sys.argv[10]) * HS])
    ucen = foc @ u; vcen = foc @ v
pxc = x0 + 0.50 * ww; pyc = y0 + 0.565 * wh
def project(P):
    P = np.asarray(P, float)
    return pxc + (P @ u - ucen) * SC, pyc - (P @ v - vcen) * SC, P @ d
su = (xx - pxc) / SC + ucen; sv = -(yy - pyc) / SC + vcen
back = 4.0 * N
OX = (su * u[0] + sv * v[0] - back * d[0]).ravel(); OY = (su * u[1] + sv * v[1] - back * d[1]).ravel(); OZ = (su * u[2] + sv * v[2] - back * d[2]).ravel()
OX = OX.astype(np.float64); OY = OY.astype(np.float64); OZ = OZ.astype(np.float64)
Hd = Hf.astype(np.float64)
K, I, J, Tt = cast(OX, OY, OZ, d[0], d[1], d[2], Hd, N, ZMAX, False)

# moon light: from the upper left, slightly behind the town
Ld = np.array([-0.62, 0.50, 0.60]); Ld /= np.linalg.norm(Ld)       # direction TO the moon
Hpad = np.pad(Hf, 1, mode='constant', constant_values=0.0)

def shade(K, I, J, Tt, OX, OY, OZ, dv):
    """colour of every hit; rays that hit nothing get NaN"""
    px = OX + dv[0] * Tt; py = OY + dv[1] * Tt; pz = OZ + dv[2] * Tt
    hit = K > 0
    h = Hf[I, J]; lev = np.clip(T[I, J] / N, 0, 1)
    # paper light box: roofs are night paper under the moon; the deeper a court, the warmer its light
    cellv = ((I * 7919 + J * 104729) % 97) / 97.0 - 0.5
    g = np.clip(1 - lev, 0, 1) ** 0.55
    GL = np.array([INK['slate'] * 0.62, INK['mauve'], INK['rose'], INK['peach'], INK['gold'], INK['cream']])
    q = g * (len(GL) - 1); q0 = np.clip(np.floor(q).astype(int), 0, len(GL) - 2); f = (q - q0)[:, None]
    base = (GL[q0] * (1 - f) + GL[q0 + 1] * f) * (1 + 0.06 * cellv[:, None])
    # shadow ray
    eps = 1e-3
    sx_ = px + Ld[0] * eps; sy_ = py + Ld[1] * eps; sz_ = pz + Ld[2] * eps + 1e-4
    # nudge off walls along the normal
    wx = K == 2; wy = K == 3
    sx_ = np.where(wx, px - np.sign(dv[0]) * 2e-3, sx_); sy_ = np.where(wy, py - np.sign(dv[1]) * 2e-3, sy_)
    Ks, _, _, _ = cast(sx_, sy_, sz_, Ld[0], Ld[1], Ld[2], Hd, N, ZMAX, False)
    lit = (Ks == 0).astype(np.float32)
    nx = np.where(wx, -np.sign(dv[0]), 0.0); ny = np.where(wy, -np.sign(dv[1]), 0.0); nz = np.where(K == 1, 1.0, 0.0)
    ndl = np.clip(nx * Ld[0] + ny * Ld[1] + nz * Ld[2], 0, 1)
    # ambient occlusion on treads from taller neighbours, highlight on free front edges
    fx = px - np.floor(px); fy = py - np.floor(py)
    ao = np.zeros(px.shape, np.float32); edge = np.zeros(px.shape, np.float32)
    top = K == 1
    for (di, dj, dist) in ((0, 1, 1 - fx), (0, -1, fx), (1, 0, 1 - fy), (-1, 0, fy)):
        hn = Hpad[I + 1 + di, J + 1 + dj]
        taller = np.clip((hn - h) / 1.5, 0, 1)
        ao = np.maximum(ao, taller * np.exp(-dist / 0.30))
        lower = (hn < h - 1e-6)
        edge = np.maximum(edge, lower * np.exp(-dist / 0.045))
    # walls: darker toward their foot
    below = np.clip((h - pz) / 6.0, 0, 1)
    roof = top & (lev > 0.999)
    moonl = 0.55 + 0.45 * lit
    col = base * np.where(roof, moonl, 0.80 + 0.20 * lit)[:, None]
    col = col * (1 - np.where(roof, 0.30, 0.38)[:, None] * ao[:, None]) + (0.16 * edge * top)[:, None] * INK['cream']
    wall = wx | wy
    outer = (wy & (I == 0) & (py < 1e-3)) | (wx & (J == N - 1) & (px > N - 1e-3)) | (wx & (J == 0) & (px < 1e-3)) | (wy & (I == N - 1) & (py > N - 1e-3))
    gw = np.clip(1 - pz / ZMAX, 0, 1) ** 0.55
    q = gw * (len(GL) - 1); q0 = np.clip(np.floor(q).astype(int), 0, len(GL) - 2); f = (q - q0)[:, None]
    wallc = (GL[q0] * (1 - f) + GL[q0 + 1] * f) * np.where(wx, 0.50, 0.66)[:, None] * (1 + 0.06 * cellv[:, None])
    wallc = wallc * (0.35 + 0.65 * np.clip(gw * 1.6, 0, 1))[:, None] + 0.10 * INK['deep']
    outc = (INK['ind'] * np.where(wx, 0.62, 0.95)[:, None] * (0.85 + 0.25 * lit * ndl)[:, None]) * (1 - 0.25 * below[:, None])
    lvl = pz / HS
    score = np.where(np.mod(lvl, 32.0) < 1.2, 0.86, 1.0) * (0.78 + 0.34 * pz / ZMAX)
    outc = outc * score[:, None]
    wallc = np.where(outer[:, None], outc, wallc)
    col = np.where(wall[:, None], wallc, col)
    # haze with distance along the view
    depth = px * d[0] + py * d[1]
    hz = np.clip((depth - depth[hit].min()) / (np.ptp(depth[hit]) + 1e-9), 0, 1) if hit.any() else 0
    col = col * (1 - 0.30 * hz[:, None]) + 0.30 * hz[:, None] * INK['dusk']
    col[~hit] = np.nan
    return col.astype(np.float32), px, py, pz

col, PX, PY, PZ = shade(K, I, J, Tt, OX, OY, OZ, d)
hit = (K > 0).reshape(W, W); col = col.reshape(W, W, 3)

# ---------- sky ----------
yh = y0 + 0.335 * wh                                   # horizon line on the paper
tsky = np.clip((yy - y0) / (yh - y0), 0, 1)
sky = INK['night'][None, None] * (1 - tsky[..., None]) + INK['ind'][None, None] * tsky[..., None]
glowh = np.exp(-np.maximum(yh - yy, 0) / (0.10 * wh))
sky = sky * (1 - 0.55 * glowh[..., None]) + 0.55 * glowh[..., None] * INK['dusk']
rng = np.random.default_rng(16)
# torn haze bands (paper strips)
for k, (yc, amp, c, al) in enumerate(((0.22, 0.012, INK['ind'], 0.55), (0.285, 0.010, INK['dusk'], 0.45))):
    prof = y0 + (yc + amp * noise((W,), 60 * S, 70 + k) + 0.25 * amp * noise((W,), 6 * S, 80 + k)) * wh
    m = np.clip((yy - prof[None, :]) / 1.2 + 0.5, 0, 1)
    sh = np.clip((yy - prof[None, :] + 6 * S) / (6 * S), 0, 1) * (1 - m)
    sky = sky * (1 - 0.25 * sh[..., None])
    sky = sky * (1 - al * m[..., None]) + al * m[..., None] * c
mx, my, mr = x0 + 0.125 * ww, y0 + 0.135 * wh, 0.031 * ww
rm = np.hypot(xx - mx, yy - my)
sky += (0.20 * np.exp(-rm / (0.11 * ww)) + 0.10 * np.exp(-rm / (0.30 * ww)))[..., None] * INK['cream']
ns = 150
stx = rng.uniform(x0, x1, ns); sty = y0 + rng.uniform(0, 1, ns) ** 1.6 * (yh - y0) * 0.9; stb = rng.uniform(0.25, 0.9, ns) ** 2
stars = np.zeros((W, W), np.float32)
for a_, b_, c_ in zip(stx, sty, stb):
    r_ = 1.1 * S * (0.6 + c_); xa, ya = int(a_), int(b_); k_ = int(4 * r_) + 2
    sl = (slice(max(ya - k_, 0), ya + k_ + 1), slice(max(xa - k_, 0), xa + k_ + 1))
    stars[sl] = np.maximum(stars[sl], c_ * np.clip((r_ - np.hypot(xx[sl] - a_, yy[sl] - b_)) / 1.0 + 0.5, 0, 1))
sky = sky * (1 - stars[..., None]) + stars[..., None] * INK['cream']
moon = np.clip((mr - rm) / 1.2 + 0.5, 0, 1)
mtex = 1 - 0.05 * np.clip(noise((W, W), 9 * S, 5), -2, 2)
sky = sky * (1 - moon[..., None]) + moon[..., None] * INK['cream'] * mtex[..., None]

# ---------- sea: a dark sheet that mirrors the town ----------
# ground point under each pixel
tg = -OZ / d[2]; GX = OX + d[0] * tg; GY = OY + d[1] * tg
rd = np.array([d[0], d[1], -d[2]])
rip = (0.010 * noise((W, W), 3.0 * S, 31) * (1 + (yy - yh) / wh * 2)).ravel()
Kr, Ir, Jr, Tr = cast(GX + rip * 6, GY, np.full_like(GX, 1e-4), rd[0], rd[1], rd[2] * (1 + 0.0), Hd, N, ZMAX, False)
colr, _, _, _ = shade(Kr, Ir, Jr, Tr, GX + rip * 6, GY, np.full_like(GX, 1e-4), rd)
colr = colr.reshape(W, W, 3); hitr = (Kr > 0).reshape(W, W)
tsea = np.clip((yy - yh) / (y1 - yh), 0, 1)
sea = INK['dusk'][None, None] * (1 - tsea[..., None]) ** 2.2 * 0.75 + INK['night'][None, None] * (1 - (1 - tsea[..., None]) ** 2.2 * 0.75)
sea = sea * (1 - 0.12 * glowh[..., None])
# moon path on the water
band = np.exp(-((xx - mx) / (0.035 * ww * (1 + 3 * tsea))) ** 2) * np.clip(noise((W, W), 1.0, 33) * 0.5 + 0.5 + 0.0, 0, 1)
stre = np.clip(gaussian_filter(np.random.default_rng(34).random((W, W)).astype(np.float32), (0.5 * S, 9 * S)) * 6 - 2.75, 0, 1)
sea += (0.95 * band * stre * (1 - 0.6 * tsea))[..., None] * INK['cream']
refl = np.where(hitr[..., None], np.nan_to_num(colr) * 0.55 + 0.45 * sea * 0.6, sea)
img = np.where((yy < yh)[..., None], sky, refl)
edge_sea = np.clip(1 - np.abs(yy - yh) / (1.0 * S), 0, 1)
img = img * (1 - 0.25 * edge_sea[..., None])
img = np.where(hit[..., None], np.nan_to_num(col), img)

# paper grain on everything
img = img * (1 + 0.035 * noise((W, W), 0.8 * S, 40)[..., None] + 0.02 * noise((W, W), 22 * S, 41)[..., None])

# ---------- lamps ----------
depth_buf = np.where(K > 0, Tt, 1e9).reshape(W, W)
def lamps(cells, zoff, colr, rad, gain, halo):
    global img
    glow = np.zeros((W, W), np.float32); core = np.zeros((W, W), np.float32); cnt = 0
    for (a, b) in cells:                         # a,b are 1-based table indices
        P = np.array([b - 0.5, a - 0.5, Hf[a - 1, b - 1] + zoff])
        sx, sy, sd = project(P)
        xi, yi = int(round(sx)), int(round(sy))
        if not (x0 <= xi < x1 and y0 <= yi < y1): continue
        if depth_buf[yi, xi] < sd + back - 0.6: continue          # hidden behind a block
        cnt += 1
        r = rad * SC; k = int(4 * r) + 2
        sl = (slice(max(yi - k, 0), yi + k + 1), slice(max(xi - k, 0), xi + k + 1))
        rr = np.hypot(xx[sl] - sx, yy[sl] - sy)
        core[sl] = np.maximum(core[sl], np.clip((r - rr) / 1.0 + 0.5, 0, 1))
        k = int(halo * SC * 3)
        sl = (slice(max(yi - k, 0), yi + k + 1), slice(max(xi - k, 0), xi + k + 1))
        rr = np.hypot(xx[sl] - sx, (yy[sl] - sy) * 1.5)
        glow[sl] += np.exp(-(rr / (halo * SC)) ** 2)
    g = (1 - np.exp(-gain * glow))[..., None]
    img = img + g * colr * (0.35 + 0.65 * img / (img.max() + 1e-6))
    hot = np.clip(colr * 1.1 + 0.25, 0, 1) if colr is not INK['red'] else colr
    img = img * (1 - core[..., None]) + core[..., None] * hot
    return cnt

half = [(a, b) for a in range(1, N + 1) for b in range(1, N + 1) if T[a - 1, b - 1] == N // 2]
n_half = 0
p1 = int(np.argmax(T[0] == N)) + 1                     # period of the first row
flight = [(1, b) for b in range(1, p1 + 1)]
n_red = lamps(flight, 0.45, INK['red'], 0.30, 1.2, 0.8)

# ---------- mat, captions ----------
mat = INK['mat'][None, None, :] * (1 + 0.018 * noise((W, W), 1.0 * S, 60)[..., None] + 0.012 * noise((W, W), 40 * S, 61)[..., None])
dx_in = np.minimum(np.minimum(xx - x0, x1 - xx), np.minimum(yy - y0, y1 - yy))
img *= (1 - 0.55 * np.exp(-np.maximum(np.minimum(xx - x0, yy - y0), 0) / (10 * S)) * inwin)[..., None]
out = np.where(inwin[..., None], img, mat)
bev = (dx_in < 0) & (dx_in > -3.5 * S)
out = np.where(bev[..., None], out * 0.5 + 0.5 * np.array([1, 1, 0.97], np.float32) * np.where((xx < x0) | (yy < y0), 0.80, 1.03)[..., None], out)
im = Image.fromarray((np.clip(out, 0, 1) * 255 + 0.5).astype(np.uint8)); dr = ImageDraw.Draw(im)
F = lambda nm, sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf', int(sz * S))
pc = tuple(int(v * 255) for v in INK['pencil']); rc = tuple(int(v * 255) for v in INK['red'])
dr.text((x0, y1 + int(20 * S)), 'A Town of Stairs', font=F('Regular', 34), fill=pc)
dr.text((x0, y1 + int(62 * S)), f'Every street climbs to the same roof and begins again. The first street does it in {p1} steps,',
        font=F('Italic', 15.2), fill=pc)
dr.text((x0, y1 + int(82 * S)), 'and would in a town a million times the size. Nobody has built the town where it takes thirty-two.',
        font=F('Italic', 15.2), fill=pc)
per = [int(np.argmax(T[a] == N)) + 1 for a in range(N)]
hist = {int(p): per.count(p) for p in sorted(set(per))}
fs = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf', int(9.6 * S))
dr.text((x0, y1 + int(108 * S)), f'Laver table A{n}: block (a, b) has height a∗b, where a∗1 = a+1 and a∗(b∗c) = (a∗b)∗(a∗c); {N}×{N} blocks, the near corner shown.', font=fs, fill=pc)
dr.text((x0, y1 + int(123 * S)), 'First street: ' + ', '.join(str(int(x)) for x in T[0, :p1]) + f', and again.  All {n_red} red lanterns are in sight.', font=fs, fill=pc)
t2 = f'red: the first flight of the first street, {p1} steps'
tw = dr.textlength(t2, font=F('Italic', 12.2)); dr.text((x1 - tw, y1 + int(26 * S)), t2, font=F('Italic', 12.2), fill=rc)
t3 = 'scored lines on the quay wall: every 32 units of height'
tw = dr.textlength(t3, font=F('Italic', 12.2)); dr.text((x1 - tw, y1 + int(44 * S)), t3, font=F('Italic', 12.2), fill=pc)
im.save(OUT)
info = dict(n=n, N=N, first_row=[int(x) for x in T[0, :p1]], period_first_row=p1, streets_by_period=hist,
            half_landings=len(half), half_landings_visible=n_half, red_visible=n_red, yaw=YAW, elev=ELEV, px_per_cell=float(SC))
json.dump(info, open(OUT.replace('.png', '.json'), 'w'), indent=1)
print('saved', OUT, info)
