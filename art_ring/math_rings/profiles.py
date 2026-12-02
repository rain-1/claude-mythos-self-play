"""Rotation-symmetric seamless rings.  A unit circle K turned about the z axis sweeps a surface of
revolution; its turned copies are pairwise disjoint iff the profile theta -> (rho, z) is injective.
Which unit circles have a simple closed profile, and how much volume can such a surface enclose?
circle: centre (a,0,0), unit normal n = (sin tau cos om, sin tau sin om, cos tau)."""
import numpy as np
from scipy.optimize import minimize

def circ(a, tau, om, n=1440):
    nrm = np.array([np.sin(tau)*np.cos(om), np.sin(tau)*np.sin(om), np.cos(tau)])
    e1 = np.cross(nrm, [0, 0, 1.0]); 
    if np.linalg.norm(e1) < 1e-9: e1 = np.array([1.0, 0, 0])
    e1 /= np.linalg.norm(e1); e2 = np.cross(nrm, e1)
    th = np.linspace(0, 2*np.pi, n, endpoint=False)
    return np.array([a, 0, 0]) + np.outer(np.cos(th), e1) + np.outer(np.sin(th), e2)

def profile(P):
    return np.hypot(P[:, 0], P[:, 1]), P[:, 2]

def winding(P):
    ang = np.unwrap(np.arctan2(P[:, 1], P[:, 0]))
    ang = np.append(ang, ang[0] + np.round((np.arctan2(P[0,1],P[0,0]) - ang[-1])/(2*np.pi))*2*np.pi + (ang[-1]-ang[0])*0)
    a = np.arctan2(P[:, 1], P[:, 0]); d = np.diff(np.append(a, a[0])); d = (d + np.pi) % (2*np.pi) - np.pi
    return int(np.round(d.sum()/(2*np.pi)))

def simple(rho, z):
    """total turning of the profile = +-2pi and no self-intersection (checked by min distance of far-apart samples)"""
    n = len(rho)
    dx = np.diff(np.append(rho, rho[0])); dz = np.diff(np.append(z, z[0]))
    ang = np.arctan2(dz, dx); d = np.diff(np.append(ang, ang[0])); d = (d + np.pi) % (2*np.pi) - np.pi
    turn = int(np.round(d.sum()/(2*np.pi)))
    if abs(turn) != 1: return False, 0.0
    sub = slice(None, None, 8)
    R = rho[sub]; Z = z[sub]; m = len(R)
    D = np.hypot(R[:, None] - R[None], Z[:, None] - Z[None])
    i = np.arange(m); sep = np.abs(i[:, None] - i[None]); sep = np.minimum(sep, m - sep)
    step = np.hypot(np.diff(R), np.diff(Z)).max()
    far = sep > m//6
    return True, D[far].min()

def volume(rho, z):
    dz = np.diff(np.append(z, z[0])); rm = 0.5*(rho + np.append(rho[1:], rho[0]))
    return abs(np.pi*np.sum(rm*rm*dz))

def main():
    best = (0, None); rows = []
    for a in np.linspace(0, 1.6, 81):
        for tau in np.linspace(0, np.pi/2, 91):
            for om in np.linspace(0, np.pi, 73):
                P = circ(a, tau, om, 720)
                if abs(winding(P)) != 1: continue
                rho, z = profile(P)
                ok, gap = simple(rho, z)
                if not ok or gap < 0.01: continue
                V = volume(rho, z)
                rows.append((V, a, tau, om, gap, rho.min()))
    rows.sort(reverse=True)
    print("circles that link the axis and have a simple profile:", len(rows))
    print("largest enclosed volumes (V, a, tau/deg, om/deg, selfgap, rho_min); horn torus = 2 pi^2 = %.4f" % (2*np.pi**2))
    for r in rows[:12]:
        print("  %.4f  a=%.3f tau=%.1f om=%.1f gap=%.3f rhomin=%.3f" % (r[0], r[1], np.degrees(r[2]), np.degrees(r[3]), r[4], r[5]))
    # Villarceau check: a=t, sin(tau)=t, om = 90 deg off the offset direction
    for t in (0.3, 0.6, 0.9, 0.99):
        P = circ(t, np.arcsin(t), np.pi/2); rho, z = profile(P)
        print("  Villarceau t=%.2f: V=%.4f (2 pi^2 t^2 = %.4f)  profile radius spread %.2e" % (t, volume(rho, z), 2*np.pi**2*t*t, np.ptp(np.hypot(rho-1, z))))
    np.save('rows.npy', np.array(rows))

if __name__ == '__main__':
    main()
