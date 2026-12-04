"""verify.py — brute-force checks, independent of the order sieve.

1. det M = 1 for the original blocks b = 2..150, straight from the definition (exact Bareiss).
2. the shortest runs of consecutive primes with det != 1.
3. shifted partitions (block lengths c+1, c+2, c+3, ...): the first c for which a block has det != 1,
   found from the list of close pseudoprime pairs and then confirmed from the definition.
"""
import json, sys
import numpy as np

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]

PR = primes_upto(3_000_000)

def M(ps):
    return [[1 if pow(2, pi - 1, pj) == 1 else 0 for pj in ps] for pi in ps]

def det(A):
    A = [row[:] for row in A]; n = len(A); sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None: return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[-1][-1]

if __name__ == "__main__":
    out = {}
    # 1
    bad = []
    for b in range(2, 151):
        ps = PR[b * (b + 1) // 2 + b - 1 - b: b * (b + 3) // 2]   # indices E_{b-1} .. E_b - 1 (0-based)
        ps = PR[(b - 1) * (b + 2) // 2: b * (b + 3) // 2]
        assert len(ps) == b + 1
        if det(M(ps)) != 1: bad.append(b)
    print("original blocks 2..150 with det != 1:", bad)
    out["direct_bad"] = bad
    # 2  shortest windows of consecutive odd primes with det != 1
    found = []
    for L in range(2, 13):
        for s in range(1, 400):
            ps = PR[s:s + L]
            d = det(M(ps))
            if d != 1:
                found.append((L, ps[0], ps[-1], d))
        if len(found) > 12: break
    seen = []
    for f in found:
        print("window of %d consecutive primes %d..%d: det = %d" % f)
    out["windows"] = found[:40]
    # 3  shifted partitions
    res = json.load(open(sys.argv[1]))
    fails = {}
    for c in range(0, 400):
        ends = [b * (b + 2 * c + 1) // 2 for b in range(0, 30000)]
        ends = np.array(ends)
        for r in res["mutual"]:
            kq, kp = r["kq"], r["kp"]
            bq = np.searchsorted(ends, kq); bp = np.searchsorted(ends, kp)
            if bq == bp:
                fails.setdefault(c, []).append((int(bq), r["q"], r["p"], int(ends[bq - 1]) + 1, int(ends[bq])))
    cs = sorted(fails)
    print("shifts c (block lengths c+1, c+2, ...) with a pseudoprime pair inside one block, c < 400:", len(cs))
    print("first few:", [(c, fails[c][0]) for c in cs[:6]])
    out["shift_fail_count"] = len(cs)
    out["shift_fails"] = {c: fails[c] for c in cs[:40]}
    conf = []
    for c in cs[:8]:
        for (b, q, p, i0, i1) in fails[c][:1]:
            if i1 <= len(PR):
                ps = PR[i0 - 1:i1]
                assert q in ps and p in ps
                d = det(M(ps))
                conf.append((c, b, q, p, len(ps), d))
                print("  c=%d block %d (%d primes %d..%d) holds %d and %d: det = %d" % (c, b, len(ps), ps[0], ps[-1], q, p, d))
    out["shift_confirmed"] = conf
    json.dump(out, open("data/verify.json", "w"))
