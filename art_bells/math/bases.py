"""bases.py a — strays, cycles and close pairs for base a (reads data/base<a>.npz, data/first32.npy)."""
import sys, json, math
import numpy as np
from analysis import strays, mutual, block_of, cycles_det
a = int(sys.argv[1])
d = np.load("data/base%d.npz" % a)
P, O, K = d["p"], d["ord"], d["idx"]
keep = np.array([math.gcd(int(p), a) == 1 for p in P[:50]] + [True] * (P.size - 50))
P, O, K = P[keep], O[keep], K[keep]
first = np.load("data/first32.npy")
B = first.size - 2
S = strays(P, O, K, first, 4_000_000)
S = S[np.argsort(S[:, 3], kind="stable")]
per = np.bincount(S[:, 3], minlength=B + 1)
starts = np.searchsorted(S[:, 3], np.arange(B + 2))
bad = []
for b in np.nonzero(per >= 2)[0]:
    if b < 4: continue                      # blocks holding 2 or a prime factor of a
    e = [(int(x[0]), int(x[1])) for x in S[starts[b]:starts[b + 1]]]
    rows = {p for p, q in e}; cols = {q for p, q in e}
    if not (rows & cols): continue
    adj = {}
    for p, q in e: adj.setdefault(p, []).append(q)
    color = {}; cyc = [False]
    def dfs(u):
        color[u] = 1
        for v in adj.get(u, []):
            if color.get(v, 0) == 1: cyc[0] = True
            elif color.get(v, 0) == 0: dfs(v)
        color[u] = 2
    for u in list(adj):
        if color.get(u, 0) == 0: dfs(u)
    if cyc[0]:
        mut = sorted({(min(p, q), max(p, q)) for p, q in e if (q, p) in set(e)})
        bad.append(dict(block=int(b), det=cycles_det(e), pairs=mut, lo=int(first[b]), hi=int(first[b + 1] - 1)))
Mu = mutual(P, O, K, 10.0, 2_000_000)
close = []
for q, p, dq, dp, kq, kp in Mu:
    b = block_of(kq); rho = (kp - kq) / (b + 1.0)
    if rho < 1 and b >= 4:
        close.append(dict(q=int(q), p=int(p), kq=int(kq), kp=int(kp), dq=int(dq), dp=int(dp), block=int(b), apart=int(block_of(kp) - b), rho=float(rho)))
close.sort(key=lambda r: r["block"])
print("base", a, ": blocks 4..%d" % B, " strays", len(S), " close pairs", len(close), " inside one block", sum(1 for r in close if r["apart"] == 0),
      " sum(1-rho) %.2f" % sum(1 - r["rho"] for r in close))
print("blocks with det != 1:", [(x["block"], x["det"], x["pairs"]) for x in bad])
json.dump(dict(base=a, blocks=int(B), strays=int(len(S)), close=close, bad=bad), open("data/base%d.json" % a, "w"))
