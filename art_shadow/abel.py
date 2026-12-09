"""Fractional iterates of phi(x) = exp(x) - 1 on x > 0 (MO 4347).

Abel function alpha with alpha(phi(x)) = alpha(x) + 1, from the asymptotic series at the
parabolic fixed point 0:   A(y) = -2/y + (1/3) ln y + sum a_k y^k,
alpha(x) = A(log1p^n(x)) + n.   Then phi^t = alpha^-1(alpha + t); t = 1/2 solves f(f(x)) = e^x - 1.
"""
from fractions import Fraction as F
import numpy as np

N = 14


def _mul(a, b):
    c = [F(0)] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:N - i]):
                c[i + j] += x * y
    return c


def _series():
    fact = [F(1)]
    for k in range(1, N + 3):
        fact.append(fact[-1] * k)
    g = [1 / fact[k + 1] for k in range(N)]                 # (e^y - 1)/y
    # 1/g
    ig = [F(0)] * N
    ig[0] = F(1)
    for k in range(1, N):
        ig[k] = -sum(g[j] * ig[k - j] for j in range(1, k + 1))
    # ln g
    h = g[:]; h[0] = F(0)
    lg = [F(0)] * N
    hp = [F(1)] + [F(0)] * (N - 1)
    for k in range(1, N):
        hp = _mul(hp, h)
        for i in range(N):
            lg[i] += F((-1) ** (k + 1), k) * hp[i]
    # residual R(y) = (2/y)(1 - 1/g) + ln(g)/3 - 1     (series in y, starts at y^2)
    R = [F(0)] * N
    for k in range(N - 1):
        R[k] = -2 * ig[k + 1]
    for k in range(N):
        R[k] += lg[k] / 3
    R[0] -= 1
    assert R[0] == 0 and R[1] == 0, R[:3]
    # add a_k y^k (g^k - 1), lowest term k/2 y^(k+1)
    a = {}
    gk = [F(1)] + [F(0)] * (N - 1)
    for k in range(1, N - 2):
        gk = _mul(gk, g)
        a[k] = -R[k + 1] / F(k, 2)
        for i in range(1, N - k):
            R[k + i] += a[k] * gk[i]
    return a


A_COEF = _series()
KMAX = 8


def A(y):
    return -2.0 / y + np.log(y) / 3.0 + sum(float(A_COEF[k]) * y ** k for k in range(1, KMAX + 1))


def dA(y):
    return 2.0 / y ** 2 + 1.0 / (3.0 * y) + sum(k * float(A_COEF[k]) * y ** (k - 1) for k in range(1, KMAX + 1))


def alpha(x, with_derivative=False, tol=0.02):
    """Abel function (vectorised); optionally also d alpha / dx."""
    y = np.array(x, dtype=np.float64, ndmin=1).copy()
    n = np.zeros_like(y)
    d = np.ones_like(y)
    for _ in range(100000):
        m = y > tol
        if not m.any():
            break
        d[m] /= (1.0 + y[m])
        y[m] = np.log1p(y[m])
        n[m] += 1
    a = A(y) + n
    return (a, dA(y) * d) if with_derivative else a


class Flow:
    """Tabulated alpha on [xmin, xmax] and its inverse."""

    def __init__(self, xmin=1e-3, xmax=40.0, m=400001):
        self.x = np.exp(np.linspace(np.log(xmin), np.log(xmax), m))
        self.a, self.da = alpha(self.x, True)

    def alpha(self, x):
        return np.interp(x, self.x, self.a)

    def dalpha(self, x):
        return np.interp(x, self.x, self.da)

    def inv(self, a):
        return np.interp(a, self.a, self.x)

    def iterate(self, x, t):
        return self.inv(self.alpha(x) + t)


if __name__ == '__main__':
    print({k: str(v) for k, v in A_COEF.items() if k <= 6})
    xs = np.array([0.05, 0.3, 1.0, 2.0])
    print('alpha(phi x) - alpha(x) - 1:', alpha(np.expm1(xs)) - alpha(xs) - 1)
    fl = Flow()
    c = alpha(np.array([1.0]))[0]
    half = fl.iterate(xs, 0.5)
    print('f(x)      :', half)
    print('f(f(x))   :', fl.iterate(half, 0.5), 'vs', np.expm1(xs))
    print('orbit of 1 by half steps:', [round(float(fl.inv(c + t / 2)), 5) for t in range(-12, 5)])
    # how unlike a true perspective (Moebius x/(1-x/2)) is it?  same 2-jet at 0
    x = 1.0; m = 1.0
    for k in range(1, 4):
        x = np.expm1(x); m = m / (1 - m / 2) if m < 2 else np.inf
        print(k, x, m)
