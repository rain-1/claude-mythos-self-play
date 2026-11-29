"""Laver tables A_n stored one period per row.
A_n on {1..N}, N=2^n:  a*1 = a+1 (mod N, with N itself for 0),  a*(b+1) = (a*b)*(a+1).
Row a is strictly increasing up to N over one period p(a) (a power of two), then repeats.
Rows are filled for a = N-1 down to 1 (a*b > a always); row N is the identity (period N).
"""
import numpy as np, numba as nb, sys, json, time

@nb.njit(cache=True)
def periods(n, cap):
    N = 1 << n
    off = np.zeros(N + 2, np.int64)      # off[a] start of row a in flat
    per = np.zeros(N + 1, np.int64)
    flat = np.empty(cap, np.uint32)
    pos = 0
    per[N] = N
    for a in range(N - 1, 0, -1):
        off[a] = pos
        c = a + 1
        k = 0
        while True:
            if pos >= cap:
                return per, flat, off, -1
            flat[pos] = c; pos += 1; k += 1
            if c == N:
                break
            # c*(a+1) in row c (c>a, already known)
            j = a                     # zero-based column index of (a+1)
            if c == N:
                c = a + 1
            else:
                c = flat[off[c] + (j & (per[c] - 1))]
        per[a] = k
    return per, flat, off, pos

def full(n):
    per, flat, off, pos = periods(n, 3 ** n + 10)
    N = 1 << n
    T = np.zeros((N + 1, N + 1), np.int64)
    for a in range(1, N):
        row = flat[off[a]:off[a] + per[a]]
        T[a, 1:] = np.tile(row, N // per[a])
    T[N, 1:] = np.arange(1, N + 1)
    return T[1:, 1:]

if __name__ == "__main__":
    nmax = int(sys.argv[1]); out = {}
    prev = None
    for n in range(2, nmax + 1):
        t = time.time()
        cap = min(3 ** n + 10, 6_000_000_000)
        per, flat, off, pos = periods(n, cap)
        if pos < 0: print("cap hit", n); break
        N = 1 << n
        lg = np.round(np.log2(per[1:])).astype(int)
        hist = np.bincount(lg, minlength=n + 1).tolist()
        d = None
        if prev is not None:
            d = float(np.mean(per[1:N // 2 + 1] == 2 * prev[1:N // 2 + 1]))
            assert np.all((per[1:N//2+1] == prev[1:]) | (per[1:N//2+1] == 2*prev[1:]))
            assert np.all(per[N//2+1:N] == prev[1:N//2])
        out[n] = dict(S=int(pos) + N, mean_log2=float(lg.mean()), hist=hist, d=d,
                      row1=int(per[1]),
                      first16=[int(x) for x in per[1:17]])
        print(n, "S=%d" % (pos + N), "S/S-=%.4f" % ((pos+N)/out[n-1]['S'] if n>2 else 0), "m=%.4f" % lg.mean(), "d=%s" % d, "p1=%d" % per[1], "%.1fs" % (time.time() - t), flush=True)
        prev = per.copy()
        json.dump(out, open("census.json", "w"))
