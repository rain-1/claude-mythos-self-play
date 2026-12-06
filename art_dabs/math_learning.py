"""How fast does the clipped tree give its shears away?  (Nguyen-Regev in the plane.)

Unit square, uniform, variance 1 per axis (|u| <= sqrt 3):  E u^4 = 9/5, E u^6 = 27/7.
Fourth moment in direction phi:   m4(phi) = 9/5 + (3/5) sin^2(2 phi),  minimum at the axes, m4'' = 24/5.
The estimate of the axis direction is an M-estimator; with score s its error is  sd(s) / m4'' / sqrt N.

  covariance KNOWN (no whitening):      s = 2(u^3 v + u v^3)               Var s = 4(2*27/7 + 2*(9/5)^2) = 56.78
                                        sd(phi) = 1.570 / sqrt N rad  =  89.9 deg / sqrt N
  covariance ESTIMATED from the same
  samples (symmetric whitening):        s = 2(u^3 v + u v^3) - 2 E[u^4] u v  Var s = 56.78 - 38.88 = 17.90
                                        sd(phi) = 0.881 / sqrt N rad  =  50.5 deg / sqrt N   (median |err| 34.1 deg)

So the attacker who does NOT know the covariance and has to estimate it does better, by a factor 1.78:
the sample correlation mean(uv) is exactly the part of the fourth-moment noise that whitening cancels.
"""
import numpy as np
rng = np.random.default_rng(0)


def est(U):
    best = None
    for phi0 in np.linspace(-0.6, 0.6, 7):
        phi = phi0
        for it in range(60):
            c, s = np.cos(phi), np.sin(phi)
            p = U[:, 0] * c + U[:, 1] * s; q = -U[:, 0] * s + U[:, 1] * c
            g = np.mean(4 * p ** 3 * q); h = np.mean(12 * p * p * q * q - 4 * p ** 4)
            if h <= 0: break
            step = g / h; phi -= step
            if abs(step) < 1e-12: break
        v = np.mean((U[:, 0] * np.cos(phi) + U[:, 1] * np.sin(phi)) ** 4)
        if best is None or v < best[0]: best = (v, phi)
    return best[1]


for N in (1024, 4096, 16384):
    a, b = [], []
    for t in range(600):
        U = rng.uniform(-np.sqrt(3), np.sqrt(3), (N, 2))
        a.append(est(U))
        G = U.T @ U / N
        w, V = np.linalg.eigh(G)
        Wh = V @ np.diag(w ** -0.5) @ V.T              # symmetric whitening: no extra rotation
        b.append(est(U @ Wh))
    wrap = lambda z: (np.array(z) + np.pi / 4) % (np.pi / 2) - np.pi / 4
    a = wrap(a); b = wrap(b)
    rsd = lambda z: np.median(np.abs(z)) / 0.6745
    print(f'N={N:6d}  known covariance: sd*sqrtN = {np.degrees(rsd(a)) * np.sqrt(N):6.1f} deg (theory 89.9)'
          f'   whitened by the sample covariance: {np.degrees(rsd(b)) * np.sqrt(N):6.1f} deg (theory 50.5)'
          f'   median|err|*sqrtN = {np.degrees(np.median(np.abs(b))) * np.sqrt(N):5.1f}')
U = rng.uniform(-np.sqrt(3), np.sqrt(3), (4_000_000, 2)); u, v = U[:, 0], U[:, 1]
for k in (0, 3.6):
    sc = 2 * (u ** 3 * v + u * v ** 3) - k * u * v
    print(f'score with -{k} uv:  Var = {sc.var():6.2f}   sd/4.8 = {np.degrees(sc.std() / 4.8):5.1f} deg')
