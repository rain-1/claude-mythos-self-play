"""stats.py first.npy res.json final.json — sanity checks and the heuristic rate."""
import sys, json, math
import numpy as np
first = np.load(sys.argv[1]); res = json.load(open(sys.argv[2])); fin = json.load(open(sys.argv[3]))
B = first.size - 2
lo = first[1:B + 1].astype(float); hi = first[2:B + 2].astype(float) - 1
ratio = (hi - lo) / np.sqrt(2 * lo * np.log(lo))
print("blocks 1..%d: span / sqrt(2 p ln p)  max %.3f (block %d), mean over b>1000: %.4f" % (B, ratio.max(), ratio.argmax() + 1, ratio[1000:].mean()))
assert ratio.max() < 12, "the short-order threshold C=12 must cover every block span"
print("strays:", res["strays"], " blocks with none:", res["blocks_with_no_stray"], " chains of two:", res["blocks_with_chain"],
      " longest chain:", res["longest_chain"], " blocks with a cycle:", res["bad_blocks"])
for r in fin["close"]:
    n = r["q"] * r["p"]
    assert pow(2, n - 1, n) == 1 and pow(2, r["p"] - r["q"], n) == 1
print("all %d close pairs are base-2 pseudoprimes and divide 2^(p-q) - 1" % len(fin["close"]))
rows = fin["pairs"]
Bm = fin["last_block"]
b0 = 16
dll = math.log(math.log(Bm)) - math.log(math.log(b0))
n10 = sum(1 for r in rows if r["block"] >= b0)
n1 = sum(1 for r in rows if r["block"] >= b0 and r["rho"] < 1)
ph = sum(1 - r["rho"] for r in rows if r["block"] >= b0 and r["rho"] < 1)
print("blocks %d..%d  (ln ln grows by %.3f):  pairs rho<10: %d (%.0f per unit),  rho<1: %d (%.2f per unit),  sum(1-rho): %.2f (%.2f per unit)"
      % (b0, Bm, dll, n10, n10 / dll, n1, n1 / dll, ph, ph / dll))
k10 = n10 / dll
kf = k10 / 100 / 3          # rho^2 law, then P(same block) = 1 - rho averaged with density 2 rho
print("rho^2 law from the rho<10 census: %.2f pairs with rho<1 per unit, %.2f failures per unit of ln ln b" % (k10 / 100, kf))
for target, name in ((math.log(2), "even odds"), (math.log(20), "95 %")):
    for kk, lab in ((kf, "census rate"), (ph / dll, "observed rate")):
        L = math.log(Bm) * math.exp(target / kk)
        print("  %s of a failure beyond block %d (%s %.2f): ln B = %.1f, B = 10^%.1f, primes near 10^%.1f" % (name, Bm, lab, kk, L, L / math.log(10), (2 * L + math.log(L / 1)) / math.log(10)))
hist = {}
for r in rows:
    if r["rho"] < 10: hist[int(r["rho"])] = hist.get(int(r["rho"]), 0) + 1
print("pairs by floor(rho):", [hist.get(i, 0) for i in range(10)], " (rho^2 law predicts counts proportional to 1,3,5,...,19)")
