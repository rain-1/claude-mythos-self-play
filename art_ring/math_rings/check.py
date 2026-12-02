"""Checks for the 'fat ring' lemma: the open horn-torus body
H = {x in R^3 : dist(x, C) < 1}, C the unit circle, is a disjoint union of unit circles
(the core C and one family of Villarceau circles on each torus dist = t, 0<t<1)."""
import numpy as np
rng = np.random.default_rng(1)

def circle(t, alpha, n=2000):
    """Villarceau circle on the torus (R=1, r=t), turned by alpha about the z axis."""
    th = np.linspace(0, 2*np.pi, n, endpoint=False)
    b = np.sqrt(1 - t*t)                      # cos(beta), sin(beta) = t
    x = np.cos(th)*b; y = t + np.sin(th); z = np.cos(th)*t
    ca, sa = np.cos(alpha), np.sin(alpha)
    return np.stack([ca*x - sa*y, sa*x + ca*y, z], 1)

def label(p):
    """(t, alpha) of the fibre through p."""
    rho = np.hypot(p[..., 0], p[..., 1]); z = p[..., 2]
    t = np.hypot(rho - 1, z)
    v = np.arctan2(z, rho - 1)
    u = np.arctan2(p[..., 1], p[..., 0])
    U = np.arctan2(t + np.cos(v), np.sin(v)*np.sqrt(1 - t*t))
    return t, np.mod(u - U, 2*np.pi)

# 3. disjointness and linking: Gauss linking number of random pairs of fibres
def linking(A, B):
    dA = np.roll(A, -1, 0) - A; dB = np.roll(B, -1, 0) - B
    mA = A + dA/2; mB = B + dB/2
    r = mA[:, None, :] - mB[None, :, :]
    cr = np.cross(dA[:, None, :], dB[None, :, :])
    return (np.einsum('ijk,ijk->ij', r, cr) / np.linalg.norm(r, axis=2)**3).sum() / (4*np.pi)

def main():
    # 1. each curve is a unit circle on its torus, and the label is constant on it
    worst = 0; worst_lab = 0
    for _ in range(2000):
        t = rng.uniform(0.001, 0.999); a = rng.uniform(0, 2*np.pi)
        P = circle(t, a, 400)
        c = P.mean(0)
        worst = max(worst, np.abs(np.linalg.norm(P - c, axis=1) - 1).max())
        # planarity
        s = np.linalg.svd(P - c, compute_uv=False)[2]
        worst = max(worst, s)
        tt, aa = label(P)
        d = np.abs(np.angle(np.exp(1j*(aa - a))))
        worst_lab = max(worst_lab, np.abs(tt - t).max(), d.max())
    print("unit circle / planarity defect  :", worst)
    print("label constant on fibre, defect :", worst_lab)
    
    # 2. the labels cover: random points of H get a label whose fibre passes through them
    P = rng.uniform(-2, 2, (200000, 3)); P[:, 2] /= 2
    t, a = label(P); P = P[t < 0.999]; t, a = label(P)
    err = 0
    for i in range(300):
        Q = circle(t[i], a[i], 20000)
        err = max(err, np.linalg.norm(Q - P[i], axis=1).min())
    print("point-to-own-fibre distance     :", err, "(grid 2pi/20000 = %.1e)" % (2*np.pi/20000))
    
    links = []; mind = 9
    for _ in range(400):
        t1, t2 = rng.uniform(0.02, 0.98, 2); a1, a2 = rng.uniform(0, 2*np.pi, 2)
        A = circle(t1, a1, 600); B = circle(t2, a2, 600)
        links.append(linking(A, B))
        mind = min(mind, np.linalg.norm(A[:, None] - B[None], axis=2).min())
    links = np.array(links)
    print("linking numbers: min %.4f max %.4f ; smallest gap between random fibres %.4f" % (links.min(), links.max(), mind))
    A = circle(0.5, 0.3, 600); core = circle(1e-9, 0, 600)
    print("linking with the core:", linking(A, core))
    # 4. gap between two fibres vs. distance of labels in the base disc (injectivity radius)
    for (t1, a1, t2, a2) in [(0.5, 0, 0.5, 0.01), (0.5, 0, 0.51, 0), (0.95, 0, 0.95, 0.01), (0.95, 0, 0.96, 0), (0.05, 0, 0.05, 3.14)]:
        A = circle(t1, a1, 3000); B = circle(t2, a2, 3000)
        print("  fibres (%.2f,%.2f) (%.2f,%.2f): min gap %.5f" % (t1, a1, t2, a2, np.linalg.norm(A[:, None] - B[None], axis=2).min()))
    print("volume of H = 2 pi^2 =", 2*np.pi**2)

if __name__ == '__main__':
    main()
