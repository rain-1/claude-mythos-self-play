"""tartan.py -- RSA with the textbook modulus N = 61 * 53 = 3233, e = 17.
Every unit x mod N is ONE crossing of a warp thread (the index of x mod 61, base 2) and a
weft thread (the index of x mod 53, base 2): 60 x 52 = 3120 = phi(N) crossings, each once.
Thread colour = the order of that residue, so the sett is a palindrome about the thread of 1.
Encryption x -> x^17 multiplies both thread numbers by 17: it permutes threads of one colour
among themselves, so the cloth is unchanged.  Lozenges: the orbit of the message 65.
Small saffron squares: the 16 units with x^17 = x."""
from math import gcd, lcm
import numpy as np
from carpet import *

p, q, e = 61, 53, 17
g, h = 2, 2
ip = {pow(g, i, p): i for i in range(p - 1)}
iq = {pow(h, i, q): i for i in range(q - 1)}
assert len(ip) == p - 1 and len(iq) == q - 1


def col(i, n):
    c = gcd(i, n)
    if c == n: return WHT
    if c % 5 == 0 or c % 13 == 0: return SAF
    if c % 3 == 0: return IND if c % 2 == 0 else BLUE
    if c % 4 == 0: return TEAL
    if c % 2 == 0: return WINE
    return RED


def build(tw=16, th=18):
    W, H = tw * (p - 1), th * (q - 1)
    r, c = np.mgrid[0:H, 0:W]
    i = (c // tw - (p - 1) // 2) % (p - 1)       # thread of 1 in the middle
    j = (r // th - (q - 1) // 2) % (q - 1)
    warp = np.array([col(a, p - 1) for a in range(p - 1)])[i]
    weft = np.array([col(a, q - 1) for a in range(q - 1)])[j]
    twill = ((r + c) // 2) % 2 == 0
    k = np.where(twill, warp, weft).astype(np.uint8)

    def centre(a, b):
        return (((b + (q - 1) // 2) % (q - 1)) * th + th // 2, ((a + (p - 1) // 2) % (p - 1)) * tw + tw // 2)

    def mark(a, b, rad, c_in, c_out):
        cy, cx = centre(a, b)
        dd = np.abs(r - cy) + np.abs(c - cx)
        k[dd <= rad + 1] = c_out
        k[dd <= rad - 1] = c_in

    # fixed points of encryption
    fixed = [(a, b) for a in range(p - 1) for b in range(q - 1)
             if (e - 1) * a % (p - 1) == 0 and (e - 1) * b % (q - 1) == 0]
    for a, b in fixed:
        cy, cx = centre(a, b)
        k[cy - 5:cy + 5, cx - 5:cx + 5] = BLK
        k[cy - 3:cy + 3, cx - 3:cx + 3] = SAF
    # orbit of m = 65 under repeated encryption
    m = 65
    a, b = ip[m % p], iq[m % q]
    orbit = []
    while (a, b) not in orbit:
        orbit.append((a, b))
        a, b = a * e % (p - 1), b * e % (q - 1)
    for a, b in orbit:
        mark(a, b, 6, WHT, BLK)
    a, b = orbit[0]
    mark(a, b, 8, WHT, BLK); mark(a, b, 3, RED, RED)
    # plain selvedges
    full = np.full((H + 8, W + 8), IND, np.uint8)
    full[4:-4, 4:-4] = k
    return full, fixed, orbit


if __name__ == "__main__":
    k, fixed, orbit = build()
    N = p * q
    cyc = [pow(65, pow(e, t), N) for t in range(len(orbit) + 1)]
    print("knots", k.shape, "fixed units", len(fixed), "orbit of 65:", len(orbit), cyc)
    print("lambda(N) =", lcm(p - 1, q - 1), " order of 17 mod 780 =", next(t for t in range(1, 999) if pow(e, t, 780) == 1))
    render(k, s=2, size=2048, seed=5, fringe=46).save("a_cloth_that_encryption_cannot_change.png")
