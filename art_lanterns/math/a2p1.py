"""Primes of the form a^2+1 by the classical sieve: walk a = 1,2,...; whatever is left of
v[a] = a^2+1 after dividing out earlier primes is 1 or a new prime p, which then divides
v[a + kp] and v[p - a + kp]."""
import numpy as np, sys, math
from numba import njit
@njit(cache=True)
def sieve(A):
    v = np.empty(A + 1, np.int64)
    for a in range(A + 1): v[a] = a * a + 1
    isp = np.zeros(A + 1, np.bool_)
    for a in range(1, A + 1):
        p = v[a]
        if p == a * a + 1: isp[a] = True
        if p > 1 and p <= 2 * A:      # p can still hit a later index
            for s in (a % p, (p - a) % p):
                j = s
                if j == 0: j = p
                while j <= A:
                    while v[j] % p == 0: v[j] //= p
                    j += p
    return isp
if __name__ == "__main__":
    A = int(float(sys.argv[1])); isp = sieve(A)
    np.save('a2p1_small.npy', isp[:20001])
    C = 1.3728134628
    from scipy.integrate import quad
    for e in range(2, int(round(math.log10(A))) + 1):
        X = 10 ** e; cnt = int(isp[1:X + 1].sum())
        hl = C / 2 * quad(lambda t: 1 / math.log(t), 2, X)[0]
        print(f"a <= 10^{e}: {cnt} primes a^2+1; Hardy-Littlewood (C/2) li(a) = {hl:.0f}; ratio {cnt / hl:.5f}")
    ev = isp[2::2]; idx = np.nonzero(ev)[0]; g = np.diff(idx); k = g.argmax()
    print("longest dark stretch between lit lamps: a =", 2 * idx[k] + 2, "to", 2 * idx[k + 1] + 2, "gap", 2 * g[k])
    print("first a:", [int(a) for a in np.nonzero(isp[:200])[0]])
    for d in range(10): print("last digit", d, int(isp[d::10].sum()))
