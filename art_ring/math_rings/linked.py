"""Numerical check of the first-order linking lemma.
K = unit circle in the xy-plane.  A nearby unit circle is g.K with g = exp(eps * (v, w)) a small rigid
motion (v translation, w rotation vector).  Claim: to first order the push-off is
   J(theta) = ( v_par . r(theta) ,  v_n + (w x p(theta)) . n )        (radial, axial components)
so if v_n = 0 and K' is disjoint from K then K' is LINKED with K; and in general
   linked  <=>  |v_n| |v_par| < |w_par . v_par|   (for v_par != 0)."""
import numpy as np
def linking(K, Kp):
    """exact for these curves: signed crossings of K' through the flat unit disc spanned by K"""
    z = Kp[:, 2]; zn = np.roll(z, -1); P2 = np.roll(Kp, -1, 0)
    tot = 0
    for i in np.nonzero((z > 0) != (zn > 0))[0]:
        f = z[i]/(z[i] - zn[i]); q = Kp[i] + f*(P2[i] - Kp[i])
        if q[0]**2 + q[1]**2 < 1: tot += 1 if zn[i] > z[i] else -1
    return tot
rng = np.random.default_rng(5)
th = np.linspace(0, 2*np.pi, 4000, endpoint=False)
K = np.c_[np.cos(th), np.sin(th), 0*th]

def moved(v, w, eps):
    a = np.linalg.norm(w)*eps
    k = w/np.linalg.norm(w)
    Kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    R = np.eye(3) + np.sin(a)*Kx + (1 - np.cos(a))*Kx@Kx
    return K@R.T + eps*v

flat = []; bad = 0; n_link = 0; n_un = 0; skipped = 0
for trial in range(4000):
    v = rng.standard_normal(3); w = rng.standard_normal(3); w[2] = 0
    if trial % 2 == 0: v[2] = 0                      # the v_n = 0 case
    eps = 0.004
    Kp = moved(v, w, eps)
    gap = np.linalg.norm(K[::20, None] - Kp[None, ::4], axis=2).min()
    vp = v[:2]; wp = w[:2]
    cross = abs(wp[0]*vp[0] + wp[1]*vp[1])
    lhs = abs(v[2])*np.linalg.norm(vp)
    if gap < 0.25*eps:      # push-off nearly vanishes somewhere: first order does not decide      # too close to the wall between the two cases
        skipped += 1; continue
    lk = int(round(abs(linking(K, Kp))))
    pred = 1 if lhs < cross else 0
    if lk != pred:
        bad += 1; print('  disagreement: gap/eps = %.3f, |v_n||v_par| = %.4f, |w.v| = %.4f, v_n = %.3f' % (gap/eps, lhs, cross, v[2]))
    if trial % 2 == 0: flat.append(lk == 1)
    if lk: n_link += 1
    else: n_un += 1
print("of these, pairs with v_n = 0: %d, all linked: %s" % (len(flat), all(flat)))
print("pairs tested %d (skipped %d near the wall): linked %d, unlinked %d, disagreements with the first-order rule: %d" % (n_link + n_un, skipped, n_link, n_un, bad))
