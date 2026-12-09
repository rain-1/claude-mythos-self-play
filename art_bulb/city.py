"""ALL THE WAY TO EXISTENCE -- a time exposure of one night's traffic.

Data: English Wikipedia, crawled for this picture (crawl.py).  Start at each of the 999
'vital articles' (level 3) and keep clicking the first link of the article's prose.
Every article is a junction with one way out: the road to its first link.
One car leaves each vital article and drives until it is going round in circles.
A road's brightness and its number of lanes are the number of cars that used it.
Cars driving toward the camera show white headlights, cars driving away show red tail lights:
the camera is south of town, so the colour of a road is its direction, nothing else.
Blue-white window = a vital article (a place a car set out from).  Amber lamp = any junction.
"""
import sys, math, json, collections
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter
from exposure import Plate, blur, noise

W = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
OUT = sys.argv[2] if len(sys.argv) > 2 else 'proto_city.png'
H = W * 5 // 8; K = W / 4096.0
rng = np.random.default_rng(11)

# ------------------------------------------------------------------ the graph
d = json.load(open('data/firstlinks.json'))
nxt_raw = d['nxt']; canon = d['canon']; starts_raw = d['starts']
C = lambda t: canon.get(t, t)
nxt = {k: (C(v) if v else None) for k, v in nxt_raw.items()}
starts = []
for s in starts_raw:
    c = C(s)
    if c in nxt and c not in starts: starts.append(c)
# cars: walk each start to its end; count traffic on every edge and find where each walk ends
flow = collections.Counter(); through = collections.Counter(); ends = {}
cycles = {}                                    # frozenset of cycle nodes -> ordered list
def walk(s):
    path = [s]; seen = {s: 0}; t = s
    while True:
        n = nxt.get(t)
        if n is None or n not in nxt: return path, None
        if n in seen: return path, path[seen[n]:]
        seen[n] = len(path); path.append(n); t = n
ncars = 0; hops = []
for s in starts:
    path, cyc = walk(s)
    key = frozenset(cyc) if cyc else ('dead', path[-1])
    if cyc and key not in cycles: cycles[key] = cyc
    ends[s] = key; ncars += 1
    pre = path if not cyc else path[:len(path) - len(cyc)] + ([cyc[0]] if path[len(path) - len(cyc)] == cyc[0] else [path[len(path) - len(cyc)]])
    # traffic on the way in (each edge once), not counting the endless laps
    stop = len(path) - len(cyc) if cyc else len(path) - 1
    for i in range(min(stop, len(path) - 1)):
        flow[(path[i], path[i + 1])] += 1
    for p in path[:stop + 1]: through[p] += 1
    hops.append(stop)
bykey = collections.Counter(ends.values())
print('cars', ncars, 'junctions', len(through), 'ends:', [(sorted(k) if isinstance(k, frozenset) else k, v) for k, v in bykey.most_common(8)])
print('mean hops', np.mean(hops), 'max', max(hops))

# ------------------------------------------------------------------ town plan
# every destination (a loop or a dead end) is a town; the roads into it are a tree laid out by wedges
children = collections.defaultdict(list)
for (a, b), f in flow.items(): children[b].append(a)
import functools, sys as _s
_s.setrecursionlimit(100000)
@functools.lru_cache(None)
def weight(n):
    return 1.0 + sum(weight(c) for c in children[n]) if children[n] else 1.0
import heapq
def grow(cyc, cx, cy, rad):
    """grow one town: every junction one step from its first link, each new road laid where there is room.
    Big avenues are laid first and run nearly straight; small roads fill the gaps."""
    P = {}; L = len(cyc)
    for j, n in enumerate(cyc):
        a = 2 * math.pi * j / L
        P[n] = (rad * math.cos(a), rad * 0.55 * math.sin(a)) if L > 1 else (0.0, 0.0)
    head = {n: (math.atan2(P[n][1], P[n][0]) if L > 1 else rng.uniform(0, 6.28)) for n in cyc}
    X = [P[n][0] for n in cyc]; Y = [P[n][1] for n in cyc]
    pq = []; cnt = 0
    def push(par):
        nonlocal cnt
        ks = sorted(children[par], key=lambda c: -weight(c))
        for rank, c in enumerate(ks):
            if c in P or c in cycset: continue
            heapq.heappush(pq, (-weight(c), cnt, c, par, rank)); cnt += 1
    cycset = set(cyc)
    Rt = 0.80 * math.sqrt(sum(weight(n) for n in cyc))          # the town should fill a disc, not send out two rays
    for n in cyc: push(n)
    cand = np.linspace(-1, 1, 41)
    while pq:
        _, _, c, par, rank = heapq.heappop(pq)
        px, py = P[par]; h = head[par]
        spread = math.radians(40 if rank == 0 else 115)
        base = h if rank == 0 else h + (1 if rank % 2 else -1) * math.radians(38)
        ax = np.array(X); ay = np.array(Y)
        step = 1.0 + 0.25 * rng.random() + (0.5 if weight(c) > 40 else 0.0)
        for attempt in range(6):
            ang = base + cand * spread * (1 + 0.25 * attempt)
            qx = px + step * np.cos(ang); qy = py + step * np.sin(ang)
            d = np.sqrt(((qx[:, None] - ax[None, :]) ** 2 + (qy[:, None] - ay[None, :]) ** 2))
            d[:, :] = np.where((np.abs(ax - px) < 1e-9)[None, :] & (np.abs(ay - py) < 1e-9)[None, :], 9.0, d)
            dm = d.min(1)
            out = (qx * math.cos(h) + qy * math.sin(h))            # keep going the way the road was going
            rad_out = np.hypot(qx, qy) - math.hypot(px, py)
            rq = np.hypot(qx, qy * 1.25)
            score = np.minimum(dm, 1.6) * 1.0 - 0.22 * np.abs(ang - base) + 0.10 * rad_out - 0.9 * np.clip(rq - Rt, 0, None) ** 2 + 0.05 * rng.standard_normal(len(ang))
            i = int(np.argmax(score))
            if dm[i] > 0.62 or attempt == 5: break
            step *= 1.22
        P[c] = (float(qx[i]), float(qy[i])); head[c] = float(ang[i]); X.append(P[c][0]); Y.append(P[c][1])
        push(c)
    return {n: (x + cx, y + cy) for n, (x, y) in P.items()}
pos = {}                                         # node -> (x, y) on the ground, units ~ one hop
towns = sorted(bykey.items(), key=lambda kv: -kv[1])
town_info = []; main_R = 1.0
BEAR = [222, 22, 158, 328, 180, 0, 135, 45, 250, 305, 100, 80]
for ti, (key, cnt_) in enumerate(towns):
    if isinstance(key, frozenset): cyc = cycles[key]
    else: cyc = [key[1]]
    rad = 0.9 if len(cyc) == 2 else (0.5 * len(cyc) if len(cyc) > 2 else 0.0)
    if ti > 0 and len(cyc) == 2: rad = 0.55
    local = grow(cyc, 0.0, 0.0, rad)
    if ti == 0:
        main_R = max(math.hypot(x, y) for x, y in local.values()); cx = cy = 0.0
    else:
        rl = max(math.hypot(x, y) for x, y in local.values())
        ang = math.radians(BEAR[(ti - 1) % len(BEAR)] + 5 * rng.standard_normal())
        dist = main_R * (1.02 + 0.10 * ((ti - 1) // len(BEAR))) + rl + 1.5
        cx, cy = (dist * math.cos(ang) * 1.25, dist * math.sin(ang) * 0.9) if ti > 1 else (dist * math.cos(ang) * 0.66, dist * math.sin(ang) * 0.86)
    for n, (x, y) in local.items(): pos[n] = (x + cx, y + cy)
    town_info.append((key, cyc, cx, cy, rad))
print('main town radius', main_R, 'placed', len(pos), 'towns', len(towns))
P = np.array([pos[n] for n in pos]); names = list(pos)
wx, wy = P[:, 0], P[:, 1]

# ------------------------------------------------------------------ camera: a hill south of town
ext = main_R * 1.08
CAMH = 1.15 * ext; CAMD = 1.60 * ext              # a tower / hilltop south of town, looking down at it
pitch = math.atan2(CAMH, CAMD)
cp, sp = math.cos(pitch), math.sin(pitch)
F = 1780.0 * math.hypot(CAMH, CAMD) / ext         # focal length (4096-px units): the town fills the frame
PRY = 1220.0                                      # row of the town centre
def proj(x, y):
    """ground point (x east, y north) -> screen, plus px per ground unit there"""
    yc = (y + CAMD)
    depth = np.maximum(yc * cp + CAMH * sp, 1e-3)
    up = yc * sp - CAMH * cp
    return (2048 + F * x / depth) * K, (PRY - F * up / depth) * K, F / depth * K

plate = Plate(W, H)
yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
# the ground under every pixel
v = (PRY - yy / K) / F; u = (xx / K - 2048) / F
ycg = CAMH * (cp + v * sp) / np.maximum(sp - v * cp, 1e-4)
dep = ycg * cp + CAMH * sp
GXp = u * dep; GYp = ycg - CAMD
# moonlit fields: a patchwork in ground coordinates (ornament)
from scipy.spatial import cKDTree
r5 = np.random.default_rng(5)
nf_ = 14000
seeds = r5.uniform(-3.2 * ext, 3.2 * ext, (nf_, 2)); seeds[:, 1] = r5.uniform(-1.6 * ext, 5.0 * ext, nf_)
tree = cKDTree(seeds)
fid = np.empty((H, W), np.int32)
for r0 in range(0, H, 256):
    _, fid[r0:r0 + 256] = tree.query(np.stack([GXp[r0:r0 + 256], GYp[r0:r0 + 256]], -1))
fb = r5.uniform(0.70, 1.30, nf_); fa = r5.uniform(0, np.pi, nf_)
fur = 0.5 + 0.5 * np.sin((GXp * np.cos(fa[fid]) + GYp * np.sin(fa[fid])) * 55.0 / ext * 9)
field = fb[fid] * (0.90 + 0.10 * fur)
far = np.clip(dep / dep.max(), 0, 1)
ground = np.stack([0.0042, 0.0054, 0.0092], -1)[None, None, :] * field[..., None] * (1 + 0.25 * noise(H, W, 500 * K, 2, 3))[..., None]
ground = ground * (1 - 0.45 * far[..., None]) + np.array([0.002, 0.0026, 0.005]) * far[..., None]
plate.bg += gaussian_filter(ground.astype(np.float32), (0.7, 0.7, 0))

# ------------------------------------------------------------------ roads
def catmull(pts, n):
    """Catmull-Rom through pts (m,2); n samples per span"""
    pts = np.asarray(pts, float)
    p = np.vstack([2 * pts[0] - pts[1], pts, 2 * pts[-1] - pts[-2]])
    out = []
    u = (np.arange(n) / n)[:, None]
    for i in range(len(pts) - 1):
        p0, p1, p2, p3 = p[i], p[i + 1], p[i + 2], p[i + 3]
        out.append(0.5 * ((2 * p1) + (-p0 + p2) * u + (2 * p0 - 5 * p1 + 4 * p2 - p3) * u ** 2 + (-p0 + 3 * p1 - 3 * p2 + p3) * u ** 3))
    return np.vstack(out + [pts[-1:]])
HEAD = np.array([1.0, 0.86, 0.62]); TAIL = np.array([1.0, 0.06, 0.03])
fmax = max(flow.values())
def lay_road(xy, f, loop=False):
    """xy: ground polyline (dense), f cars"""
    lanes = int(np.clip(round(math.sqrt(f) / 1.6), 1, 9))
    dxy = np.gradient(xy, axis=0); L = np.hypot(dxy[:, 0], dxy[:, 1]) + 1e-9
    tx, ty = dxy[:, 0] / L, dxy[:, 1] / L
    nx, ny = -ty, tx
    # direction to the camera on the ground
    cxd = 0 - xy[:, 0]; cyd = -CAMD - xy[:, 1]; cl = np.hypot(cxd, cyd)
    toward = (tx * cxd + ty * cyd) / cl
    wh = 1 / (1 + np.exp(-toward * 7.0))
    for li in range(lanes):
        off = (li - (lanes - 1) / 2) * LANE
        gx = xy[:, 0] + nx * off; gy = xy[:, 1] + ny * off
        sx, sy, sc = proj(gx, gy)
        seg = np.hypot(np.gradient(sx), np.gradient(sy))
        # cars are discrete: each lane's brightness wanders along its length
        wob = 0.55 + 0.9 * gaussian_filter(rng.random(len(sx)), max(2, len(sx) / 30))
        per = f / lanes
        e = (per ** 0.5) * seg * np.clip(sc / K / SREF, 0.15, 3.0) * wob
        col = HEAD[None, :] * (wh * 1.0)[:, None] + TAIL[None, :] * ((1 - wh) * 0.85)[:, None]
        plate.trail(sx, sy, col * e[:, None], w=(1 if sc.mean() / K > SREF * 0.8 else 0), gain=ROADGAIN)
LANE = 0.055; SREF = F / math.hypot(CAMD, CAMH); ROADGAIN = 0.20
# roads as chains: follow each edge, but draw whole avenues as one smooth curve where the flow continues
edges_by_child = {a: b for (a, b) in flow}
drawn = set()
order = sorted(flow.items(), key=lambda kv: -kv[1])
# build maximal chains: from each leaf-most edge go downstream while this edge is the biggest feeder of its target
biggest_feeder = {}
for (a, b), f in flow.items():
    if b not in biggest_feeder or f > flow[(biggest_feeder[b], b)]: biggest_feeder[b] = a
chains = []
heads = [a for (a, b) in flow if a not in biggest_feeder or True]
for (a, b), f in sorted(flow.items(), key=lambda kv: kv[1]):
    if (a, b) in drawn: continue
    # only start a chain at an edge whose source is not continued from upstream
    if a in biggest_feeder and (biggest_feeder[a], a) not in drawn: continue
    ch = [a]; t = a
    while t in edges_by_child and (t, edges_by_child[t]) not in drawn:
        n = edges_by_child[t]; drawn.add((t, n)); ch.append(n)
        if biggest_feeder.get(n) != t: break
        t = n
    chains.append(ch)
for (a, b) in flow:
    if (a, b) not in drawn: chains.append([a, b]); drawn.add((a, b))
nlay = 0
for ch in chains:
    if any(n not in pos for n in ch): continue
    pts = np.array([pos[n] for n in ch])
    if len(pts) < 2: continue
    dense = catmull(pts, 26)
    # lay piece by piece because the flow changes at each junction
    for i in range(len(ch) - 1):
        f = flow[(ch[i], ch[i + 1])]
        seg = dense[i * 26:(i + 1) * 26 + 1]
        # resample finer where it is close to the camera
        sx, sy, sc = proj(seg[:, 0], seg[:, 1])
        plen = np.hypot(np.diff(sx), np.diff(sy)).sum()
        n = int(max(8, plen * 1.6))
        u = np.linspace(0, 1, n); idx = u * (len(seg) - 1)
        i0 = np.clip(idx.astype(int), 0, len(seg) - 2); fr = (idx - i0)[:, None]
        fine = seg[i0] * (1 - fr) + seg[i0 + 1] * fr
        lay_road(fine, f); nlay += 1
# the loops: cars that arrive go round for the rest of the night -> the brightest road in town
for key, cyc, cx, cy, rad in town_info:
    if len(cyc) < 2: continue
    pts = np.array([pos[n] for n in cyc] + [pos[cyc[0]]])
    # an oval through the loop's junctions
    m = len(cyc); aa = np.linspace(0, 2 * np.pi, 400)
    c0 = pts[:-1].mean(0); rx = np.abs(pts[:-1, 0] - c0[0]).max() + 0.25; ry = np.abs(pts[:-1, 1] - c0[1]).max() + 0.25
    if m == 2:                                   # two junctions: a long oval with one at each end
        rx = np.hypot(*(pts[0] - pts[1])) / 2; ry = 0.42 * rx
        ang = math.atan2(pts[1][1] - pts[0][1], pts[1][0] - pts[0][0])
        ox_ = rx * np.cos(aa); oy_ = ry * np.sin(aa)
        oval = np.stack([c0[0] + ox_ * math.cos(ang) - oy_ * math.sin(ang), c0[1] + ox_ * math.sin(ang) + oy_ * math.cos(ang)], -1)
    else:
        oval = np.stack([c0[0] + rx * np.cos(aa), c0[1] + ry * np.sin(aa)], -1)
    arrivals = sum(v for k, v in bykey.items() if k == key)
    sx, sy, sc = proj(oval[:, 0], oval[:, 1]); plen = np.hypot(np.diff(sx), np.diff(sy)).sum()
    n = int(max(200, plen * 1.6)); idx = np.linspace(0, len(oval) - 1, n); i0 = np.clip(idx.astype(int), 0, len(oval) - 2); fr = (idx - i0)[:, None]
    lay_road(oval[i0] * (1 - fr) + oval[i0 + 1] * fr, arrivals * 3.0)
print('road pieces', nlay)

# ------------------------------------------------------------------ lamps
vital = set(starts)
nodes = [n for n in pos]
gx = np.array([pos[n][0] for n in nodes]); gy = np.array([pos[n][1] for n in nodes])
sx, sy, sc = proj(gx, gy)
thr = np.array([through.get(n, 1) for n in nodes], float)
isv = np.array([n in vital for n in nodes])
amber = np.array([1.0, 0.55, 0.16]); window = np.array([0.62, 0.80, 1.0])
dim = np.clip(sc / K / SREF, 0.2, 2.5) ** 1.5
# vital articles: a pale window, set a little off the road
offx = rng.normal(0, 0.10, len(nodes)); offy = rng.normal(0, 0.10, len(nodes))
vx, vy, _ = proj(gx + offx, gy + offy)
plate.trail(vx[isv], vy[isv], window[None, :] * dim[isv][:, None], w=1, gain=3.2)
plate.trail(sx[~isv], sy[~isv], amber[None, :] * (dim[~isv] * (0.5 + 0.25 * np.sqrt(thr[~isv])))[:, None], w=1, gain=1.2)
hub = thr >= max(25, 0.03 * ncars)
plate.lamp(sx[hub], sy[hub], amber[None, :] * (dim[hub] * np.sqrt(thr[hub]) / 6)[:, None], gain=2.2)
for key, cyc, cx, cy, rad in town_info[:1]:
    for n in cyc:
        x_, y_, s_ = proj(np.array([pos[n][0]]), np.array([pos[n][1]]))
        plate.lamp(x_, y_, np.array([0.75, 0.95, 1.0]), gain=26)
# street lamps along every road and a few houses round every vital article (ornament)
lx = []; ly = []
for ch in chains:
    if any(n not in pos for n in ch) or len(ch) < 2: continue
    pts = catmull(np.array([pos[n] for n in ch]), 12)
    seg = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1])); cum = np.concatenate([[0], np.cumsum(seg)])
    sgrid = np.arange(0.12, cum[-1], 0.24)
    px_ = np.interp(sgrid, cum, pts[:, 0]); py_ = np.interp(sgrid, cum, pts[:, 1])
    tx_ = np.gradient(px_) if len(px_) > 1 else np.zeros_like(px_); ty_ = np.gradient(py_) if len(py_) > 1 else np.zeros_like(py_)
    ln = np.hypot(tx_, ty_) + 1e-9; side = np.where(np.arange(len(px_)) % 2 == 0, 1, -1) * 0.05
    lx.append(px_ - ty_ / ln * side); ly.append(py_ + tx_ / ln * side)
lx = np.concatenate(lx); ly = np.concatenate(ly)
a_, b_, c_ = proj(lx, ly)
plate.trail(a_, b_, amber[None, :] * (np.clip(c_ / K / SREF, 0.2, 2.5) ** 1.6 * (0.5 + 0.5 * rng.random(len(a_))))[:, None], w=0, gain=0.9)
vg = np.where(isv)[0]
hx = np.repeat(gx[vg], 7) + rng.normal(0, 0.16, len(vg) * 7); hyy = np.repeat(gy[vg], 7) + rng.normal(0, 0.16, len(vg) * 7)
a_, b_, c_ = proj(hx, hyy)
hc = np.where(rng.random(len(a_))[:, None] < 0.8, np.array([1.0, 0.70, 0.36])[None, :], np.array([1.0, 0.85, 0.6])[None, :])
plate.trail(a_, b_, hc * (np.clip(c_ / K / SREF, 0.2, 2.5) ** 1.6 * rng.random(len(a_)) ** 1.5)[:, None], w=0, gain=1.2)

# glow of the town on the low haze
Lnow = plate.light()
plate.bg += (blur(Lnow, 60 * K) * 0.14 + blur(Lnow, 300 * K) * 0.06).astype(np.float32)
out = plate.develop(exposure=1.5, grain=0.010, seed=5)
Plate.save(out, OUT)
json.dump(dict(cars=ncars, junctions=len(through), ends=[(sorted(k) if isinstance(k, frozenset) else list(k), v) for k, v in bykey.most_common()],
               mean_hops=float(np.mean(hops)), max_hops=int(max(hops)),
               top_roads=[(a, b, f) for (a, b), f in sorted(flow.items(), key=lambda kv: -kv[1])[:40]]), open('data/city_stats.json', 'w'), indent=1)
print('saved', OUT)
