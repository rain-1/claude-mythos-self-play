import numpy as np, json, math
K = 20000
I = np.load('I_20000_1.0.npy'); D = np.load('D_20000_1.0.npy'); G = np.load('G_20000_1.0.npy'); L = G-D
c = json.load(open('constants.json')); a, bE, bW, C = c['a'], c['bE'], c['bW'], c['C']
k = np.arange(K+1, dtype=float)
print("D_k = I_{k+1}-I_k > 0 for all 2<=k<=%d:" % (K-1), bool((D[2:K] > 0).all()), "  (D_1 = %.6f)" % D[1])
print("D_k decreasing for 3<=k<=%d:" % (K-2), bool((np.diff(D[3:K]) < 0).all()))
print("gain_k > 0, loss_k > 0 for all k:", bool((G[1:K] > 0).all()), bool((L[1:K] > 0).all()))
print("gain_k > loss_k for 2<=k:", bool((G[2:K] > L[2:K]).all()), " ratio loss/gain at k=1,2,3,4:", np.round(L[1:5]/G[1:5], 4))
v = lambda q: (1.5*a-G[q]*q**2.5)*q**.5
for k0 in (78, 312, 1250):
    x = [(k0*4**j)**-0.5 for j in range(3)]; y = [v(k0*4**j) for j in range(3)]
    M = np.array([[1, x[j], x[j]**2] for j in range(3)]); B, c1, c2 = np.linalg.solve(M, y)
    print("  2 b_W by 3-point extrapolation from k0=%d: %.4f   (predicted 3 pi^2 e^(2-e)/4 = %.4f)" % (k0, B, 2*bW))
print("\n   k      (C-I_k)        a k^-1.5 - b k^-2    ratio    | gain k^2.5 (->%.5f)  [3a/2-gain k^2.5] sqrt k (->%.4f) | loss k^3 (->%.5f)" % (1.5*a, 2*bW, 2*bE))
for kk in [16, 64, 256, 1024, 4096, 8192, 16000, 19999]:
    pred = a*kk**-1.5-(bE+bW)*kk**-2.0
    print("%6d  %.6e   %.6e   %.5f  |  %.6f     %.4f    |   %.5f" % (kk, C-I[kk], pred, (C-I[kk])/pred, G[kk]*kk**2.5, (1.5*a-G[kk]*kk**2.5)*kk**.5, L[kk]*kk**3))
# Richardson on gain k^2.5 = A - B k^-1/2 + c k^-1 using k, 4k, 16k
for k0 in (250, 500, 1000, 1249):
    y = [G[k0*4**j]*(k0*4**j)**2.5 for j in range(3)]; x = [(k0*4**j)**-0.5 for j in range(3)]
    M = np.array([[1, -x[j], x[j]**2] for j in range(3)]); A, B, c2 = np.linalg.solve(M, y)
    print("Richardson k0=%d: A=%.5f (3a/2=%.5f)  B=%.4f (2b_W=%.4f)" % (k0, A, 1.5*a, B, 2*bW))
ks = [1, 2, 4, 16, 64, 256, 1024, 4096, 16384]
def sci(v):
    m, e = ("%.3e" % v).split('e'); return "%s e%d" % (m, int(e))
tab = dict(k=[f"{q:,}" for q in ks], I=["%.8f" % I[q] for q in ks], gain=[sci(G[q]) for q in ks], loss=[sci(L[q]) for q in ks],
           g52=["%.4f" % (G[q]*q**2.5) for q in ks], l3=["%.4f" % (L[q]*q**3) for q in ks],
           lim=['∞', "%.8f" % C, '0', '0', "%.4f" % (1.5*a), "%.4f" % (2*bE)],
           foot="MathOverflow 417026.  Paper of sheet k = ∫ dx / h(x) over x > 0, h the tower of 2k storeys; gained and lost are the changes from sheet k to sheet k+1.  "
                "Quadrature for every k ≤ 20,000: gained > lost for all k ≥ 2.")
json.dump(tab, open('table.json', 'w'), indent=1, ensure_ascii=False)
