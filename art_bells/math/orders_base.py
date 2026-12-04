"""orders_base.py (generated from orders.py): the same sieve for another base, BASE = env ORD_BASE.

orders.py — multiplicative order of 2 modulo every prime p < LIMIT (default 2^32).

Keeps the primes whose order is 'short': ord_p(2) <= C * sqrt(2 p ln p)  (C = 12),
i.e. short compared with the length of the block of consecutive primes p lives in.
Also returns the number of primes in each segment, so prime indices can be rebuilt.

usage: python3 orders.py [log2 limit] [out.npz]
"""
import sys, time, math, os
BASE = int(os.environ.get('ORD_BASE', '3'))
import numpy as np
from numba import njit, prange

SEG = 1 << 22


@njit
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


@njit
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


@njit
def small_primes(n):
    s = np.ones(n + 1, np.uint8)
    s[:2] = 0
    i = 2
    while i * i <= n:
        if s[i]:
            for j in range(i * i, n + 1, i):
                s[j] = 0
        i += 1
    return np.nonzero(s)[0].astype(np.int64)


@njit
def do_segment(lo, hi, sp, C, cap):
    """numbers m in [lo, hi); p = m + 1.  returns kept (p, ord, rank in segment), count of primes."""
    n = hi - lo
    # isp[i] : lo + i + 1 is prime
    isp = np.ones(n, np.uint8)
    for r in sp:
        if r * r > hi + 1:
            break
        # multiples of r among p = lo+1 .. hi
        start = ((lo + 1 + r - 1) // r) * r
        if start < r * r:
            start = r * r
        for q in range(start, hi + 1, r):
            isp[q - lo - 1] = 0
    if lo == 0:
        isp[0] = 0  # p = 1
        isp[1] = 0  # p = 2 : skip, 2 has no order
    e = np.empty(n, np.int64)
    res = np.empty(n, np.int64)
    for i in range(n):
        e[i] = lo + i
        res[i] = lo + i
    for r in sp:
        if r > hi:
            break
        start = ((lo + r - 1) // r) * r
        if start == 0:
            start = r
        for m in range(start, hi, r):
            i = m - lo
            if isp[i]:
                p = m + 1
                ok = True
                while res[i] % r == 0:
                    res[i] //= r
                    if ok:
                        if powmod(BASE, e[i] // r, p) == 1:
                            e[i] //= r
                        else:
                            ok = False
    kp = np.empty(cap, np.int64)
    ko = np.empty(cap, np.int64)
    kr = np.empty(cap, np.int64)
    nk = 0
    npr = 0
    for i in range(n):
        if isp[i]:
            p = lo + i + 1
            if res[i] > 1:
                R = res[i]
                if powmod(BASE, e[i] // R, p) == 1:
                    e[i] //= R
            if e[i] <= C * math.sqrt(2.0 * p * math.log(p)):
                if nk < cap:
                    kp[nk] = p
                    ko[nk] = e[i]
                    kr[nk] = npr
                nk += 1
            npr += 1
    return kp, ko, kr, nk, npr


@njit(parallel=True)
def run(s0, s1, sp, C, cap):
    ns = s1 - s0
    KP = np.zeros((ns, cap), np.int64)
    KO = np.zeros((ns, cap), np.int64)
    KR = np.zeros((ns, cap), np.int64)
    NK = np.zeros(ns, np.int64)
    NP = np.zeros(ns, np.int64)
    for s in prange(ns):
        lo = (s0 + s) * SEG
        kp, ko, kr, nk, npr = do_segment(lo, lo + SEG, sp, C, cap)
        KP[s] = kp
        KO[s] = ko
        KR[s] = kr
        NK[s] = nk
        NP[s] = npr
    return KP, KO, KR, NK, NP


if __name__ == "__main__":
    # usage: orders.py L out.npz            -> primes below 2^L
    #        orders.py L outprefix L0 base  -> primes in [2^L0, 2^L), base = pi(2^L0); one file per 2^32
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    out = sys.argv[2] if len(sys.argv) > 2 else "short_orders.npz"
    L0 = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    nseg = (1 << L) // SEG
    sp = small_primes(1 << (L // 2 + 1))
    C = 12.0
    P, O, K = [], [], []
    base = int(sys.argv[4]) if len(sys.argv) > 4 else 1   # primes counted so far (2 is counted, never tested)
    t0 = time.time()
    step = 32
    s = (1 << L0) // SEG if L0 else 0
    chunk = 1024
    while s < nseg:
        s1 = min(nseg, s + (1 if s == 0 else step))
        if s == 1:
            s1 = 32
        cap = 400000 if s == 0 else 30000
        KP, KO, KR, NK, NP = run(s, s1, sp, C, cap)
        assert NK.max() <= cap, NK.max()
        for j in range(s1 - s):
            n = NK[j]
            P.append(KP[j, :n]); O.append(KO[j, :n]); K.append(KR[j, :n] + base + 1)
            base += NP[j]
        s = s1
        if s % 128 == 0 or s == nseg:
            print(f"seg {s}/{nseg}  primes so far {base}  kept {sum(len(x) for x in P)}  {time.time()-t0:.0f}s", flush=True)
        if L0 and (s % chunk == 0 or s == nseg):
            np.savez(f"{out}_{s // chunk:03d}.npz", p=np.concatenate(P), ord=np.concatenate(O), idx=np.concatenate(K), nprimes=base)
            P, O, K = [], [], []
    if not L0:
        P = np.concatenate(P); O = np.concatenate(O); K = np.concatenate(K)
        np.savez(out, p=P, ord=O, idx=K, nprimes=base)
        print("done", len(P), "kept; pi(limit) =", base)
