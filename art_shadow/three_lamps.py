"""Three Lamps.  The 27 beads of {0,1,2}^3 on the shortest wire, seen only as its three shadows.

A bent wire of 13 straight pieces threads all 27 beads once each (MO 499505).  It hangs behind
the cloth with the cube's body diagonal pointing at the audience; a red, a green and a blue lamp
stand on the three cube axes through its centre.  Each lamp therefore looks straight down one
axis and its shadow is a nine-dots picture (cyan = no red, magenta = no green, yellow = no
blue); the three rhombi are the three faces of an isometric cube.  Everything is a true central
projection of one object.
"""
import sys, json
from fractions import Fraction as F
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from screen import *

SC = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
OUT = sys.argv[2] if len(sys.argv) > 2 else 'three_lamps.png'
SOLFILE = sys.argv[3] if len(sys.argv) > 3 else 'math_box/sol13_d0.json'
SOLIDX = int(sys.argv[4]) if len(sys.argv) > 4 else 0
FLIP = int(sys.argv[5]) if len(sys.argv) > 5 else 0      # which corner of the box touches the cloth
PERM = int(sys.argv[6]) if len(sys.argv) > 6 else 0      # which axis gets which lamp
FIGX = float(sys.argv[7]) if len(sys.argv) > 7 else 250.0
W = H = int(4096 * SC)
rng = np.random.default_rng(27)

A = 215.0 * SC            # lattice spacing
DIST = 1.975 * A           # cube centre behind the cloth
DLAMP = 34.0 * A          # lamps: distance from the cube centre along each axis
CX, CY = 2280.0 * SC, 2040.0 * SC
TH0 = np.radians(90.0)    # in-plane direction of axis 0 (y down): lamp 0 below, its shadow above
BEAD = 0.215 * A
WIRE = 0.038 * A
LAMP_R = 0.30 * A         # lamp size (penumbra)

E = np.array([[np.cos(TH0 + k * 2 * np.pi / 3) * np.sqrt(2 / 3), np.sin(TH0 + k * 2 * np.pi / 3) * np.sqrt(2 / 3), -1 / np.sqrt(3)]
              for k in range(3)])
C0 = np.array([CX, CY, -DIST])
LAMPS = [C0 + DLAMP * E[k] for k in range(3)]


def world(p):
    p = np.asarray(p, float)
    return C0 + A * ((p - 1.0) @ E)


def proj(q, l):
    t = (0.0 - l[2]) / (q[..., 2] - l[2])
    return l[:2] + (q[..., :2] - l[:2]) * t[..., None]


def sigma_of(q, l):
    z = -q[..., 2]
    return LAMP_R * z / (-l[2] - z) * 0.5


NB = 6


class Shadow:
    """Depth-binned shadow masks of one lamp."""

    def __init__(self, l):
        self.l = l
        self.ims = [Image.new('L', (W, H), 255) for _ in range(NB)]
        self.dr = [ImageDraw.Draw(im) for im in self.ims]
        self.smax = sigma_of(np.array([0, 0, -(DIST + 3.6 * A)]), l)

    def bin(self, q):
        s = float(sigma_of(q, self.l))
        return min(NB - 1, max(0, int(NB * s / self.smax)))

    def sphere(self, c, r, tone=0):
        v = self.l - c
        d = np.linalg.norm(v); v /= d
        a = np.cross(v, [0.3, 0.5, 0.8]); a /= np.linalg.norm(a)
        b = np.cross(v, a)
        cc = c + v * r * r / d
        rr = r * np.sqrt(1 - (r / d) ** 2)
        t = np.linspace(0, 2 * np.pi, 48, endpoint=False)
        pts = cc + rr * (np.cos(t)[:, None] * a + np.sin(t)[:, None] * b)
        self.dr[self.bin(c)].polygon([tuple(p) for p in proj(pts, self.l)], fill=tone)

    def rod(self, q0, q1, r, tone=0):
        n = max(2, int(np.linalg.norm(q1 - q0) / (0.2 * A)) + 1)
        ts = np.linspace(0, 1, n + 1)
        ax = (q1 - q0) / np.linalg.norm(q1 - q0)
        mids = q0 + (q1 - q0) * ts[:, None]
        side = np.cross(ax, self.l - mids)
        side /= np.linalg.norm(side, axis=1)[:, None]
        Lp, Rp = proj(mids + r * side, self.l), proj(mids - r * side, self.l)
        for k in range(n):
            self.dr[self.bin(0.5 * (mids[k] + mids[k + 1]))].polygon(
                [tuple(Lp[k]), tuple(Lp[k + 1]), tuple(Rp[k + 1]), tuple(Rp[k])], fill=tone)
        for k in (0, n):
            c = proj(mids[k], self.l)
            rr = np.linalg.norm(Lp[k] - Rp[k]) / 2
            self.dr[self.bin(mids[k])].ellipse([c[0] - rr, c[1] - rr, c[0] + rr, c[1] + rr], fill=tone)

    def transmission(self):
        T = np.ones((H, W), np.float32)
        for k, im in enumerate(self.ims):
            a = np.asarray(im, np.float32) / 255.0
            s = (k + 0.5) / NB * self.smax
            T *= ndi.gaussian_filter(a, max(0.7 * SC, s))
        return T


def load_solution():
    from itertools import permutations
    sols = json.load(open(SOLFILE))
    V = np.array([[float(F(c)) for c in v] for v in sols[SOLIDX]['V']])
    for k in range(3):
        if (FLIP >> k) & 1:
            V[:, k] = 2 - V[:, k]
    return V[:, list(list(permutations(range(3)))[PERM])]


def fit(V):
    """Choose the lattice spacing and the centre so that all three wire shadows fit the cloth."""
    global A, DIST, DLAMP, BEAD, WIRE, LAMP_R, C0, LAMPS, CX, CY
    for _ in range(3):
        DIST, DLAMP, BEAD, WIRE, LAMP_R = 1.975 * A, 34.0 * A, 0.215 * A, 0.038 * A, 0.30 * A
        C0 = np.array([CX, CY, -DIST])
        LAMPS = [C0 + DLAMP * E[k] for k in range(3)]
        P = np.vstack([proj(np.array([world(p) for p in V]), l) for l in LAMPS])
        lo, hi = P.min(0), P.max(0)
        box = np.array([[150 * SC, 150 * SC], [W - 150 * SC, H - 400 * SC]])
        sc = min((box[1] - box[0]) / (hi - lo))
        A *= sc
        CX += (box[0][0] + box[1][0]) / 2 - (lo[0] + hi[0]) / 2 * 1.0
        CY += (box[0][1] + box[1][1]) / 2 - (lo[1] + hi[1]) / 2 * 1.0
        CX = W / 2 + (CX - W / 2) * 1.0
    print('fit: A = %.1f px, centre (%.0f, %.0f)' % (A / SC, CX / SC, CY / SC))


def figure():
    """A small puppet pressed to the cloth, looking up: flat things have one shadow."""
    import procession as pr
    k = 470 * SC
    pr.RS = 2 * k
    x0, yg = FIGX * SC, H - 150 * SC
    pr.V1 = yg / pr.RS
    hd = Hide(W, H, 2)
    pr.dancer(hd, x0 / pr.RS, 1)
    T = hd.array()
    # keep only the figure's own cell (the rod below the ground is hidden by the log)
    return leather(T, rng, 0.9)


def main():
    V = load_solution()
    fit(V)
    Vw = np.array([world(p) for p in V])
    print('wire z range (must be < 0):', Vw[:, 2].min() / A, Vw[:, 2].max() / A)
    grid = [np.array([i, j, k]) for i in range(3) for j in range(3) for k in range(3)]
    cols = np.eye(3, dtype=np.float32)
    lin = np.zeros((H, W, 3), np.float32)
    for li, l in enumerate(LAMPS):
        sh = Shadow(l)
        # the box: 12 edges of thin thread (half-transparent)
        for a in range(3):
            for b0 in (0, 2):
                for c0 in (0, 2):
                    p0 = np.zeros(3); p1 = np.zeros(3)
                    p0[a], p1[a] = 0, 2
                    p0[(a + 1) % 3] = p1[(a + 1) % 3] = b0
                    p0[(a + 2) % 3] = p1[(a + 2) % 3] = c0
                    sh.rod(world(p0), world(p1), 0.016 * A, tone=120)
        for k in range(len(Vw) - 1):
            sh.rod(Vw[k], Vw[k + 1], WIRE)
        for p in grid:
            sh.sphere(world(p), BEAD)
        # two hanging threads from the top of the picture to the wire's highest corners
        T = sh.transmission()
        lat = l[:2]
        cen = np.array([CX, CY]) + 0.05 * (lat - np.array([CX, CY]))
        field = lamp(H, W, cen[0], cen[1], 4300 * SC, 1.0)
        lin += (field * T)[..., None] * cols[li]
        pw = proj(Vw, l); print('wire shadow bbox', np.round(pw.min(0) / SC), np.round(pw.max(0) / SC))
        pc = proj(world(np.array([1, 1, 1])), l)
        print('lamp', li, 'shadow of the centre at', np.round(pc / SC))
    lin *= np.array([1.0, 0.92, 0.76], np.float32) * 1.22
    fig = blur3(figure(), 1.0 * SC)
    lin *= fig
    Y = np.mgrid[0:H, 0:W][0].astype(np.float32)
    edge = (H - 136 * SC) + 7 * SC * noise(1, W, 120 * SC, rng)[0][None, :]
    logm = np.clip((Y - edge) / (2.5 * SC), 0, 1)
    lin *= (1 - (1 - np.array([0.030, 0.016, 0.010], np.float32)) * logm[..., None])
    # vignette of the night around the cloth
    vg = lamp(H, W, CX, CY, 3000 * SC, 1.6)[..., None]
    img = develop(lin * vg, cloth(H, W, rng), rng, exposure=1.0, glow=0.14)
    img.save(OUT)
    print('saved', OUT)


if __name__ == '__main__':
    main()
