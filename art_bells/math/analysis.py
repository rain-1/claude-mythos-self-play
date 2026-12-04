"""analysis.py — the off-diagonal ones of every block matrix, their cycles, and the near misses.

M[i][j] = 1  iff  p_j | 2^(p_i - 1) - 1  iff  ord_{p_j}(2) | p_i - 1.
Call an off-diagonal one a 'stray': row prime p, column prime q, d = ord_q(2) | p - q.
det M = 1 unless the strays of the block contain a directed cycle.
A 2-cycle {p, q} is exactly a base-2 pseudoprime pq with both factors in one block.

usage: python3 analysis.py short.npz first.npy out.json
"""
import sys, json, math
import numpy as np
from numba import njit


@njit(cache=True)
def mulmod(a, b, m):
    if m < 4294967296:
        return (a * b) % m
    q = np.uint64(float(a) * float(b) / float(m))
    r = np.int64(a * b - q * m)
    while r < 0:
        r += np.int64(m)
    while r >= np.int64(m):
        r -= np.int64(m)
    return np.uint64(r)


@njit(cache=True)
def powmod(b, e, m):
    r = np.uint64(1)
    m = np.uint64(m)
    b = np.uint64(b) % m
    while e > 0:
        if e & 1:
            r = mulmod(r, b, m)
        b = mulmod(b, b, m)
        e >>= 1
    return r


@njit(cache=True)
def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):          # deterministic below 3.4e14
        x = powmod(a, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = mulmod(x, x, np.uint64(n))
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


@njit(cache=True)
def block_of(k):
    """block number b of the k-th prime (k>=1): smallest b with b(b+3)/2 >= k"""
    b = int((math.sqrt(8.0 * k + 9.0) - 3.0) / 2.0)
    while b * (b + 3) // 2 < k:
        b += 1
    while b > 1 and (b - 1) * (b + 2) // 2 >= k:
        b -= 1
    return b


@njit(cache=True)
def strays(P, O, K, first, cap):
    """all strays (row p, column q, order d, block b) in complete blocks"""
    out = np.zeros((cap, 4), np.int64)
    n = 0
    B = first.size - 2            # last block whose end is known
    for i in range(P.size):
        q = P[i]; d = O[i]
        b = block_of(K[i])
        if b > B:
            continue
        lo = first[b]; hi = first[b + 1] - 1
        if d > hi - lo:
            continue
        p = q - ((q - lo) // d) * d
        while p <= hi:
            if p != q and is_prime(p):
                out[n, 0] = p; out[n, 1] = q; out[n, 2] = d; out[n, 3] = b
                n += 1
            p += d
    return out[:n]


@njit(cache=True)
def mutual(P, O, K, Cw, cap):
    """pairs q < p with ord_q | p - q and ord_p | p - q, p - q <= Cw sqrt(2 q ln q)"""
    out = np.zeros((cap, 6), np.int64)
    n = 0
    for i in range(P.size):
        q = P[i]; d = O[i]
        W = Cw * math.sqrt(2.0 * q * math.log(q))
        if d > W:
            continue
        t = 1
        while t * d <= W:
            p = q + t * d
            j = np.searchsorted(P, p)
            if j < P.size and P[j] == p:
                if (p - q) % O[j] == 0:
                    out[n, 0] = q; out[n, 1] = p; out[n, 2] = d; out[n, 3] = O[j]
                    out[n, 4] = K[i]; out[n, 5] = K[j]
                    n += 1
            t += 1
    return out[:n]


def cycles_det(edges):
    """edges: list of (p, q) meaning M[p][q] = 1.  exact determinant of the block via the stray subgraph"""
    from fractions import Fraction
    verts = sorted({v for e in edges for v in e})
    ix = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    A = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for p, q in edges:
        A[ix[p]][ix[q]] = Fraction(1)
    det = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return 0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]; det = -det
        det *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / A[c][c]
                for k in range(c, n):
                    A[r][k] -= f * A[c][k]
    return int(det)


if __name__ == "__main__":
    short, firstf, outf = sys.argv[1:4]
    d = np.load(short)
    P, O, K = d["p"], d["ord"], d["idx"]
    first = np.load(firstf)
    B = first.size - 2
    print("kept primes", P.size, "complete blocks", B, "last prime in them", first[B + 1] - 1)

    S = strays(P, O, K, first, 2_000_000)
    print("strays:", len(S))
    per = np.bincount(S[:, 3], minlength=B + 1)
    res = {"blocks": int(B), "last_prime": int(first[B + 1] - 1), "strays": int(len(S))}
    # mean strays per block in octaves of b
    octs = []
    b0 = 2
    while b0 <= B:
        b1 = min(B, 2 * b0 - 1)
        octs.append((b0, b1, float(per[b0:b1 + 1].mean()), int(per[b0:b1 + 1].max())))
        b0 *= 2
    res["strays_per_block_octaves"] = octs
    for o in octs:
        print("blocks %6d..%6d  mean strays %.3f  max %d" % o)
    res["blocks_with_no_stray"] = int((per[2:] == 0).sum())

    # cycles: only blocks with >= 2 strays can have one
    bad = []
    order = np.argsort(S[:, 3], kind="stable")
    S = S[order]
    starts = np.searchsorted(S[:, 3], np.arange(B + 2))
    ncheck = 0
    longest = 0
    for b in np.nonzero(per >= 2)[0]:
        e = S[starts[b]:starts[b + 1]]
        edges = [(int(x[0]), int(x[1])) for x in e]
        # quick test: is there any vertex that is both a row and a column?
        rows = {p for p, q in edges}; cols = {q for p, q in edges}
        if not (rows & cols):
            continue
        ncheck += 1
        # longest path / cycle detection by DFS
        adj = {}
        for p, q in edges:
            adj.setdefault(p, []).append(q)
        color = {}
        cyc = False
        def dfs(u, depth):
            global longest
            cy = False
            color[u] = 1
            longest = max(longest, depth)
            for v in adj.get(u, []):
                if color.get(v, 0) == 1:
                    cy = True
                elif color.get(v, 0) == 0:
                    cy |= dfs(v, depth + 1)
            color[u] = 2
            return cy
        for u in list(adj):
            if color.get(u, 0) == 0:
                cyc |= dfs(u, 0)
        if cyc:
            bad.append((int(b), edges, cycles_det(edges)))
    print("blocks with a chain of two strays:", ncheck, " longest chain:", longest)
    print("blocks with a cycle:", bad)
    res["blocks_with_chain"] = ncheck
    res["longest_chain"] = int(longest)
    res["bad_blocks"] = bad

    Mu = mutual(P, O, K, 10.0, 1_000_000)
    rows = []
    for q, p, dq, dp, kq, kp in Mu:
        b = block_of(kq)
        rho = (kp - kq) / (b + 1.0)
        same = block_of(kp) == b
        rows.append(dict(q=int(q), p=int(p), n=int(q) * int(p), dq=int(dq), dp=int(dp), kq=int(kq), kp=int(kp),
                         block=int(b), blocks_apart=int(block_of(kp) - b), rho=float(rho), same=bool(same)))
    rows.sort(key=lambda r: r["rho"])
    res["mutual"] = rows
    print("two-factor pseudoprimes with factors within 10 block-widths:", len(rows))
    for r in rows[:25]:
        print("  %d = %d * %d  ord %d, %d  primes #%d, #%d  block %d (+%d)  rho %.3f" % (
            r["n"], r["q"], r["p"], r["dq"], r["dp"], r["kq"], r["kp"], r["block"], r["blocks_apart"], r["rho"]))
    res["phase_average"] = float(sum(max(0.0, 1 - r["rho"]) for r in rows))
    print("sum of (1-rho)+ :", res["phase_average"])
    np.save(outf.replace(".json", "_strays.npy"), S)
    json.dump(res, open(outf, "w"))
