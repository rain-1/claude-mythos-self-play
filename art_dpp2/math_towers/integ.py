"""I_k = int_0^inf dx / h_{2k}(x),  h_1=x, h_{n+1}=x^{h_n}   (MO 417026)
Quadrature: Gauss-Legendre panels graded geometrically toward 0, e^-e (both sides),
e^(1/e) (left side); to the right of e^(1/e) a uniform grid in s = nu^(-1/2), nu = x - eta,
which resolves the escape front of every tower height up to m = 2K.
Outputs I_k and the differences D_k = I_{k+1}-I_k accumulated node by node (no cancellation)."""
import numpy as np, numba as nb, sys, json, math
K = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
REF = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0     # grid refinement factor
E = math.e; X0 = math.exp(-E); ETA = math.exp(1/E)
gx, gw = np.polynomial.legendre.leggauss(20)
def panels(edges):
    xs = []; ws = []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append((a+b)/2 + (b-a)/2*gx); ws.append((b-a)/2*gw)
    return np.concatenate(xs), np.concatenate(ws)
def graded(c, far, sign, tiny=1e-15, r=None):
    r = r or 1.35**(1/REF)
    n = int(math.ceil(math.log(far/tiny)/math.log(r)))
    d = far * r**(-np.arange(n+1))[::-1]
    d = np.concatenate([[0.0], d])
    e = c + sign*d
    return np.sort(e)
X = []; W = []
for edges in (graded(0.0, X0/2, +1), graded(X0, X0/2, -1), graded(X0, 0.5-X0, +1),
              np.linspace(0.5, 1.0, int(12*REF)+1), graded(ETA, ETA-1.0, -1)):
    x, w = panels(edges); X.append(x); W.append(w)
# right of eta: s = nu^-1/2 uniform up to SMAX, then graded panels to nu=0; and nu from NU1 up to 6
SMAX = 2*K*0.3087*1.08 + 60.0     # escape front of h_m sits at s = 0.3087 m
ds = 0.004/REF
NU1 = 0.02
s_edges = np.arange(1/math.sqrt(NU1), SMAX+ds, ds*20)      # each panel 20 GL nodes wide = 20*ds
s, ws_ = panels(s_edges)
X.append(ETA + s**-2.0); W.append(ws_*2*s**-3.0)
x, w = panels(graded(ETA, s_edges[-1]**-2.0, +1, tiny=1e-18)); X.append(x); W.append(w)
x, w = panels(np.concatenate([np.linspace(ETA+NU1, 2.0, int(40*REF)+1), np.linspace(2.0, 8.0, int(40*REF)+1)[1:]])); X.append(x); W.append(w)
X = np.concatenate(X); W = np.concatenate(W)
print("nodes", len(X), "K", K, flush=True)

@nb.njit(parallel=True, cache=True)
def run(X, W, K):
    nt = nb.get_num_threads()
    I = np.zeros((nt, K+1)); D = np.zeros((nt, K+1)); G = np.zeros((nt, K+1))
    for i in nb.prange(len(X)):
        t = nb.get_thread_id()
        lx = math.log(X[i]); h = X[i]; prev = 0.0
        for m in range(2, 2*K+3):
            a = h*lx
            if a > 700.0:
                # tower has escaped: every later even storey contributes 0 (odd/even both huge)
                if m % 2 == 0 and m >= 4:
                    k = m//2
                    if k-1 >= 1 and k-1 <= K: D[t, k-1] += W[i]*(0.0 - prev)
                elif m % 2 == 1:
                    k = (m+1)//2
                    if k-1 >= 1 and k-1 <= K: D[t, k-1] += W[i]*(0.0 - prev)
                break
            h = math.exp(a)
            if m % 2 == 0:
                k = m//2
                v = 1.0/h
                if k <= K: I[t, k] += W[i]*v
                if k >= 2 and k-1 <= K:
                    D[t, k-1] += W[i]*(v - prev)
                    if X[i] < 1.0: G[t, k-1] += W[i]*(v - prev)
                prev = v
    return I.sum(0), D.sum(0), G.sum(0)
import time; t0 = time.time()
I, D, G = run(X, W, K)
print("time", time.time()-t0)
np.save(f"I_{K}_{REF}.npy", I); np.save(f"D_{K}_{REF}.npy", D); np.save(f"G_{K}_{REF}.npy", G)
for k in [1,2,3,4,5,6,8,10,16,32,64,128,256,512,1024,2048,4096,8192,16384]:
    if k < K: print(k, "%.14f" % I[k], "D=%.6e" % D[k], "k^2.5 D=%.6f" % (D[k]*k**2.5), "gain=%.6e loss=%.6e" % (G[k], G[k]-D[k]))
print("min D over k=1..K-1:", D[1:K].min(), "argmin", 1+D[1:K].argmin(), "all positive:", bool((D[1:K] > 0).all()))
