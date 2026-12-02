"""Is Villarceau's family the only rotation-symmetric way to fill a ring with unit circles?  No.
Deform the family  (a, tau) = (t, asin t)  to  (t, asin(t) * (1 + eps * (1 - t)))  [om = 90 deg] and
test that the profiles in the (rho, z) half-plane are still simple and strictly nested."""
import numpy as np
from profiles import circ, profile, simple, volume, winding
from matplotlib.path import Path

def nested(eps, ts):
    prev = None; ok = True; worst = 9
    for t in ts:
        tau = np.arcsin(t)*(1 + eps*(1 - t))
        P = circ(t, tau, np.pi/2, 720)
        if abs(winding(P)) != 1: return False, 0, 0
        rho, z = profile(P)
        s, gap = simple(rho, z)
        if not s: return False, 0, 0
        if prev is not None:
            inside = Path(np.c_[rho, z]).contains_points(prev)
            if not inside.all(): return False, 0, 0
            d = np.hypot(prev[:, 0][:, None] - rho[None], prev[:, 1][:, None] - z[None]).min()
            worst = min(worst, d)
        prev = np.c_[rho, z]
    return True, worst, volume(rho, z)

ts = np.linspace(0.02, 0.98, 49)
for eps in (0.0, 0.05, 0.1, 0.2, 0.3, -0.05, -0.1, -0.2):
    ok, w, V = nested(eps, ts)
    print("eps = %+.2f : nested %s   smallest gap between consecutive profiles %.4f (dt = 0.02)   outer volume %.3f" % (eps, ok, w, V))
