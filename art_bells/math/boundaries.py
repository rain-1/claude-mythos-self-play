"""boundaries.py — first prime of every block.

Blocks: (2,3), (5,7,11), (13,17,19,23), ...  block b has b+1 primes,
ends at prime number E_b = b(b+3)/2 and starts at prime number E_{b-1}+1.

usage: python3 boundaries.py [log2 limit] [out.npy]   -> array first[b], b = 1..B (first[0] unused)
"""
import sys, time
import numpy as np
from numba import njit, prange
from orders import small_primes, SEG


@njit(parallel=True, cache=True)
def sieve_batch(s0, ns, sp):
    out = np.ones((ns, SEG), np.uint8)   # out[s, i] : s*SEG + i is prime
    for s in prange(ns):
        lo = (s0 + s) * SEG
        hi = lo + SEG
        for r in sp:
            if r * r >= hi:
                break
            start = ((lo + r - 1) // r) * r
            if start < r * r:
                start = r * r
            for q in range(start, hi, r):
                out[s, q - lo] = 0
        if lo == 0:
            out[s, 0] = 0
            out[s, 1] = 0
    return out


@njit(cache=True)
def scan(bits, lo, count, targets, tpos, vals):
    flat = bits.ravel()
    n = flat.size
    for i in range(n):
        if flat[i]:
            count += 1
            if tpos < targets.size and count == targets[tpos]:
                vals[tpos] = lo + i
                tpos += 1
    return count, tpos


if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    out = sys.argv[2] if len(sys.argv) > 2 else "first.npy"
    nseg = (1 << L) // SEG
    sp = small_primes(1 << (L // 2 + 1))
    B = 200000
    b = np.arange(0, B + 1, dtype=np.int64)
    targets = (b[:-1] * (b[:-1] + 3)) // 2 + 1      # start index of block b+1 ... shift below
    # start index of block b (b>=1) is E_{b-1}+1
    vals = np.zeros(targets.size, np.int64)
    count = 0; tpos = 0; t0 = time.time()
    step = 16
    for s in range(0, nseg, step):
        ns = min(step, nseg - s)
        bits = sieve_batch(s, ns, sp)
        count, tpos = scan(bits, s * SEG, count, targets, tpos, vals)
        if s % 512 == 0:
            print(s, nseg, count, tpos, f"{time.time()-t0:.0f}s", flush=True)
    first = np.zeros(tpos + 1, np.int64)
    first[1:] = vals[:tpos]           # first[b] = first prime of block b
    np.save(out, first)
    print("pi =", count, "blocks started:", tpos, "first few", first[1:8])
