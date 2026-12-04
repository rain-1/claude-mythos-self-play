"""csidh.py -- the toy CSIDH graph: supersingular Montgomery curves y^2 = x^3 + A x^2 + x
over F_419 (419 = 4*3*5*7 - 1) and their 3-, 5-, 7-isogenies with F_p-rational kernel.
Checks: every image is supersingular, each l gives one 27-cycle, the three steps commute."""
import random, json
p = 419
L = (3, 5, 7)
inv = lambda a: pow(a, p - 2, p)
QR = {x * x % p for x in range(p)}

def npoints(A):
    n = 1
    for x in range(p):
        r = (x * x * x + A * x * x + x) % p
        n += 1 if r == 0 else (2 if r in QR else 0)
    return n

def add(P, Q, A):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3 * x1 * x1 + 2 * A * x1 + 1) * inv(2 * y1) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1) % p
    x3 = (lam * lam - A - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)

def mul(k, P, A):
    R = None
    while k:
        if k & 1: R = add(R, P, A)
        P = add(P, P, A); k >>= 1
    return R

def sqrt(a):
    return pow(a, (p + 1) // 4, p)           # p = 3 mod 4

def step(A, l, rng):
    """codomain of the l-isogeny whose kernel is the F_p-rational subgroup of order l (Renes)"""
    while True:
        x = rng.randrange(1, p)
        r = (x * x * x + A * x * x + x) % p
        if r not in QR or r == 0: continue
        K = mul((p + 1) // l, (x, sqrt(r)), A)
        if K is not None: break
    tau, sig, Q = 1, 0, K
    for _ in range(l - 1):
        tau = tau * Q[0] % p
        sig = (sig + Q[0] - inv(Q[0])) % p
        Q = add(Q, K, A)
    assert Q is None
    return tau * (A - 3 * sig) % p

rng = random.Random(1)
SS = [A for A in range(p) if (A * A - 4) % p and npoints(A) == p + 1]
print(len(SS), "supersingular A:", SS)
nxt = {l: {A: step(A, l, rng) for A in SS} for l in L}
for l in L:
    assert set(nxt[l].values()) == set(SS)
    A, n = nxt[l][0], 1
    while A != 0: A, n = nxt[l][A], n + 1
    print(f"l={l}: cycle through A=0 has length {n}")
for a in L:
    for b in L:
        assert all(nxt[a][nxt[b][A]] == nxt[b][nxt[a][A]] for A in SS)
print("the three steps commute on all", len(SS), "curves")
ring = [0]
while nxt[3][ring[-1]] != 0: ring.append(nxt[3][ring[-1]])
pos = {A: i for i, A in enumerate(ring)}
k = {l: pos[nxt[l][0]] for l in L}
for l in L:
    assert all(pos[nxt[l][A]] == (pos[A] + k[l]) % len(ring) for A in SS)
print("ring (3-walk from 0):", ring)
print("steps on the ring:", k)
json.dump({"ring": ring, "k": k}, open(__file__.replace("csidh.py", "csidh.json"), "w"))
