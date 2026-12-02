"""(1) Check the closed formula  V = 2 pi^2 * a * sin(tau) * |sin(om)|  (= 2 pi^2 |det(c, z, n)|)
for the volume inside the surface swept by a unit circle turned about the z axis.
(2) Can circles that do NOT link the axis be nested (a seamless shell with no core)?
For a base circle, the profile moves with normal velocity  sum_i d_i g_i(theta)  when the parameters
(a, tau, om, h) move by d.  A nested family through the base exists only if some d makes this > 0 for all theta:
a linear programme."""
import numpy as np
from scipy.optimize import linprog
from profiles import circ, profile, simple, volume, winding
rng = np.random.default_rng(3)

err = 0
for _ in range(3000):
    a, tau, om = rng.uniform(0, 3), rng.uniform(0, np.pi/2), rng.uniform(0, np.pi)
    P = circ(a, tau, om, 2880); rho, z = profile(P)
    ok, gap = simple(rho, z)
    if not ok or gap < 0.02: continue
    err = max(err, abs(volume(rho, z) - 2*np.pi**2*a*np.sin(tau)*abs(np.sin(om))))
print("formula V = 2 pi^2 a sin(tau)|sin(om)| : largest error over random simple profiles %.2e" % err)

def prof(par, n=360):
    a, tau, om, h = par
    P = circ(a, tau, om, n); rho, z = profile(P)
    return rho, z + h

def margin(par, n=360):
    rho, z = prof(par, n)
    tx = np.gradient(rho); tz = np.gradient(z)       # periodic ends are fine for a sign test (trim below)
    tx = (np.roll(rho, -1) - np.roll(rho, 1))/2; tz = (np.roll(z, -1) - np.roll(z, 1))/2
    nrm = np.hypot(tx, tz); nx, nz = tz/nrm, -tx/nrm
    G = []
    for i in range(4):
        e = np.zeros(4); e[i] = 1e-5
        r1, z1 = prof(np.array(par) + e, n); r0, z0 = prof(np.array(par) - e, n)
        G.append(((r1 - r0)*nx + (z1 - z0)*nz)/2e-5)
    G = np.array(G).T                                    # n x 4
    # maximise m subject to G d >= m, |d| <= 1   (and also try the other orientation by symmetry d -> -d)
    c = np.zeros(5); c[4] = -1
    A = np.c_[-G, np.ones(len(G))]
    res = linprog(c, A_ub=A, b_ub=np.zeros(len(G)), bounds=[(-1, 1)]*4 + [(None, None)])
    return res.x[4], res.x[:4]

link = []; nolink = []
while len(link) < 300 or len(nolink) < 600:
    a, tau, om = rng.uniform(0, 3.0), rng.uniform(0.05, np.pi/2), rng.uniform(0.05, np.pi - 0.05)
    P = circ(a, tau, om, 720); rho, z = profile(P)
    ok, gap = simple(rho, z)
    if not ok or gap < 0.05 or rho.min() < 0.03: continue
    w = abs(winding(P))
    if w == 1 and len(link) >= 300: continue
    if w == 0 and len(nolink) >= 600: continue
    m, d = margin((a, tau, om, 0.0))
    (link if w == 1 else nolink).append((m, a, tau, om))
link = np.array(link); nolink = np.array(nolink)
print("circles linking the axis    : %d sampled, LP margin min %.4f median %.4f  (>0 means a nested family passes through)" % (len(link), link[:, 0].min(), np.median(link[:, 0])))
print("circles NOT linking the axis: %d sampled, LP margin max %.2e median %.2e" % (len(nolink), nolink[:, 0].max(), np.median(nolink[:, 0])))
i = nolink[:, 0].argmax(); print("   best non-linking candidate: margin %.3e at a=%.3f tau=%.1f om=%.1f" % (nolink[i, 0], nolink[i, 1], np.degrees(nolink[i, 2]), np.degrees(nolink[i, 3])))
