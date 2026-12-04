"""powers.py short.npz — bases 4, 8, 16, 32 for free from the base-2 orders: ord_p(2^k) = ord_p(2) / gcd(ord_p(2), k).
The kept list (ord_p(2) <= 12 sqrt(2 p ln p)) is complete for pairs within Cw = 12/k block lengths."""
import sys, json, math
import numpy as np
from analysis import mutual, block_of
d = np.load(sys.argv[1]); P, O, K = d["p"], d["ord"], d["idx"]
out = {}
for k in (2, 3, 4, 5):
    Ok = O // np.gcd(O, k)
    Mu = mutual(P, Ok, K, min(3.0, 12.0 / k), 4_000_000)
    close = []
    for q, p, dq, dp, kq, kp in Mu:
        b = block_of(kq); rho = (kp - kq) / (b + 1.0)
        if rho < 1 and b >= 4:
            close.append(dict(q=int(q), p=int(p), block=int(b), apart=int(block_of(kp) - b), rho=float(rho)))
    close.sort(key=lambda r: r["block"])
    ins = [r for r in close if r["apart"] == 0]
    print("base %d: primes to %d (block %d): pairs with rho<1: %d, inside one block: %d %s, sum(1-rho) %.2f" % (
        2 ** k, P[-1], block_of(int(K[-1])), len(close), len(ins), [(r["q"], r["p"], r["block"]) for r in ins][:8], sum(1 - r["rho"] for r in close)))
    out[2 ** k] = dict(close=close, inside=ins)
json.dump(out, open("data/powers.json", "w"))
