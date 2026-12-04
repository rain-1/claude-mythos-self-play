"""final.py — everything that needs only prime indices: close pseudoprime pairs, and shifted partitions.

usage: python3 final.py out.json short32.npz [wide_*.npz ...]
"""
import sys, json, math, glob
import numpy as np
from analysis import mutual, block_of

outf = sys.argv[1]
files = [f for f in sys.argv[2:] if f.endswith(".npz")]
P = []; O = []; K = []
for f in files:
    d = np.load(f)
    P.append(d["p"]); O.append(d["ord"]); K.append(d["idx"])
P = np.concatenate(P); O = np.concatenate(O); K = np.concatenate(K)
assert (np.diff(P) > 0).all()
print("primes with a short order:", P.size, "up to", P[-1], "= prime number", K[-1], " block", block_of(int(K[-1])))
Mu = mutual(P, O, K, 10.0, 4_000_000)
rows = []
for q, p, dq, dp, kq, kp in Mu:
    b = block_of(kq)
    rows.append(dict(q=int(q), p=int(p), dq=int(dq), dp=int(dp), kq=int(kq), kp=int(kp), block=int(b),
                     apart=int(block_of(kp) - b), rho=float((kp - kq) / (b + 1.0))))
rows.sort(key=lambda r: r["rho"])
print("pairs within 10 block lengths:", len(rows))
for r in rows:
    if r["rho"] < 1.3:
        print("  %d * %d  ord %d, %d  primes #%d, #%d  block %d (+%d)  rho %.3f" % (r["q"], r["p"], r["dq"], r["dp"], r["kq"], r["kp"], r["block"], r["apart"], r["rho"]))
same = [r for r in rows if r["apart"] == 0]
print("pairs inside one block of the original partition:", same)
close = [r for r in rows if r["rho"] < 1]
dodge = float(np.prod([r["rho"] for r in close]))
print("pairs closer than one block length:", len(close), " sum(1-rho) = %.3f" % sum(1 - r["rho"] for r in close), " prod(rho) = %.3f" % dodge)
# growth: how many close pairs per octave of block number
tab = []
b0 = 2
Bmax = block_of(int(K[-1]))
while b0 <= Bmax:
    b1 = 2 * b0 - 1
    tab.append((b0, b1, sum(1 for r in rows if b0 <= r["block"] <= b1 and r["rho"] < 1),
                sum(1 for r in rows if b0 <= r["block"] <= b1 and r["rho"] < 3),
                sum(1 for r in rows if b0 <= r["block"] <= b1)))
    b0 *= 2
print("octave of blocks: pairs with rho<1, <3, <10")
for t in tab: print("  %6d..%6d : %3d %4d %5d" % t)
# shifted partitions: block lengths c+1, c+2, ...   (c = 1 is the question's)
kq = np.array([r["kq"] for r in rows]); kp = np.array([r["kp"] for r in rows])
NC = 400
first_fail = []
for c in range(NC):
    # block of index k under shift c: smallest b with b(b+2c+1)/2 >= k
    def blk(k):
        b = np.ceil((-(2 * c + 1) + np.sqrt((2 * c + 1) ** 2 + 8.0 * k)) / 2).astype(np.int64)
        b = np.where(b * (b + 2 * c + 1) // 2 < k, b + 1, b)
        b = np.where((b - 1) * (b + 2 * c) // 2 >= k, b - 1, b)
        return b
    bq = blk(kq); bp = blk(kp)
    ok = bq == bp
    if ok.any():
        i = np.nonzero(ok)[0][np.argmin(kq[ok])]
        first_fail.append(dict(c=c, block=int(bq[i]), length=int(bq[i] + c), q=rows[i]["q"], p=rows[i]["p"], n_fail=int(ok.sum())))
    else:
        first_fail.append(dict(c=c, block=0, length=0, q=0, p=0, n_fail=0))
surv = [f["c"] for f in first_fail if f["block"] == 0]
print("shifts c < %d with no pseudoprime pair inside a block:" % NC, surv)
# starting offsets: drop the first s primes, then cut blocks of 2, 3, 4, ... (s = 0 is the question's)
def blk0(k):
    b = np.ceil((-3 + np.sqrt(9 + 8.0 * k)) / 2).astype(np.int64)
    b = np.where(b * (b + 3) // 2 < k, b + 1, b)
    b = np.where((b - 1) * (b + 2) // 2 >= k, b - 1, b)
    return b
offsets = []
for s in range(2000):
    m = kq > s
    bq = blk0(kq[m] - s); bp = blk0(kp[m] - s)
    ok = bq == bp
    offsets.append(int(bq[ok].min()) if ok.any() else 0)
clean = [s for s in range(400) if offsets[s] == 0]
print("offsets s < 400 with no pair inside a block: %d;  s < 2000: %d" % (len(clean), sum(1 for o in offsets if o == 0)))
print(clean)
checked = int(sys.argv[sys.argv.index("--checked") + 1]) if "--checked" in sys.argv else Bmax - 1
json.dump(dict(offsets=offsets, checked_blocks=checked, limit=int(P[-1]), last_index=int(K[-1]), last_block=int(Bmax), pairs=rows, close=close, dodge=dodge,
               octaves=tab, shifts=first_fail, survivors=surv), open(outf, "w"))
