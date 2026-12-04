"""Where do the points of order n of ALL Edwards curves x^2+y^2=1+d x^2 y^2 lie?
Substitute d = (x^2+y^2-1)/(x^2 y^2) into the addition law and factor."""
import sympy as sp, sys, time
x, y = sp.symbols('x y')
d = (x**2 + y**2 - 1) / (x**2 * y**2)

def add(P, Q):
    x1, y1 = P; x2, y2 = Q
    t = d * x1 * x2 * y1 * y2
    return (sp.cancel((x1 * y2 + y1 * x2) / (1 + t)), sp.cancel((y1 * y2 - x1 * x2) / (1 - t)))

P = (x, y)
mult = {1: P}
def M(n):
    if n not in mult:
        mult[n] = add(M(n - 1), P) if n % 2 else add(M(n // 2), M(n // 2))
    return mult[n]

def locus(n):
    """polynomial whose zero set (inside the pencil) is the points of exact order n"""
    if n % 2:
        m = n // 2
        a = sp.numer(sp.together(M(m + 1)[0] + M(m)[0]))
        b = sp.numer(sp.together(M(m + 1)[1] - M(m)[1]))
    else:
        # [n/2]P = (0,-1)
        a = sp.numer(sp.together(M(n // 2)[0]))
        b = sp.numer(sp.together(M(n // 2)[1] + 1))
    g = sp.gcd(a, b)
    return sp.factor_list(g)

for n in (list(map(int, sys.argv[1:])) or [3, 4, 5, 6, 7, 8, 9, 10, 12, 11, 13, 16]):
    t0 = time.time()
    c, fs = locus(n)
    out = []
    for f, e in fs:
        out.append((sp.Poly(f, x, y).total_degree(), e, sp.count_ops(f)))
    print(n, "factors (degree, mult, size):", out, f"{time.time()-t0:.1f}s", flush=True)
    for f, e in fs:
        if sp.Poly(f, x, y).total_degree() <= 8:
            print("     ", f, flush=True)
