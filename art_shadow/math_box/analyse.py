"""Turn search output into exact polygonal chains, verify them independently, reduce by the
48 symmetries of the cube and reversal, and measure how far outside the box each one goes."""
import sys, pickle, json
from fractions import Fraction as F
from itertools import permutations, product

L, lines, S = pickle.load(open('tables.pkl', 'rb'))
P = list(product(range(3), repeat=3))


def pt(i, t):
    p, d = L[i]
    return tuple(F(a) + t * b for a, b in zip(p, d))


def frac(x):
    return F(x).limit_denominator(60)


def chain(tok, nseg):
    ls = [int(tok[2 * k]) for k in range(nseg)]
    V = []
    for k in range(1, nseg):
        V.append(pt(ls[k], S[ls[k]][ls[k - 1]]))
    # free ends: outermost covered grid point
    a0 = float(tok[1]); t0 = frac(a0 - 1e-3) if abs(frac(a0 - 1e-3) - a0 + 1e-3) < 1e-6 else frac(a0 + 1e-3)
    start = pt(ls[0], t0)
    end = pt(ls[-1], frac(float(tok[-1])))
    return [start] + V + [end]


def on_seg(p, a, b):
    ab = [y - x for x, y in zip(a, b)]; ap = [y - x for x, y in zip(a, p)]
    cr = (ab[1]*ap[2]-ab[2]*ap[1], ab[2]*ap[0]-ab[0]*ap[2], ab[0]*ap[1]-ab[1]*ap[0])
    if any(cr):
        return False
    dot = sum(x * y for x, y in zip(ab, ap)); return 0 <= dot <= sum(x * x for x in ab)


def verify(V):
    """Every grid point lies on the chain; no point is passed twice (a turn at a point counts once)."""
    hits = {p: [] for p in P}
    for k in range(len(V) - 1):
        for p in P:
            if on_seg(p, V[k], V[k + 1]):
                hits[p].append(k)
    for p, h in hits.items():
        if not h:
            return False
        if len(h) == 1:
            continue
        if len(h) == 2 and h[1] == h[0] + 1 and V[h[1]] == p:
            continue
        return False
    return True


SYM = [(p, s) for p in permutations(range(3)) for s in product((0, 1), repeat=3)]


def canon(V):
    best = None
    for p, s in SYM:
        W = [tuple((2 - v[p[k]]) if s[k] else v[p[k]] for k in range(3)) for v in V]
        for X in (W, W[::-1]):
            key = tuple(X)
            if best is None or key < best:
                best = key
    return best


def stats(V):
    exc = max(max(-min(v), max(v) - 2) for v in V)           # Chebyshev distance outside [0,2]^3
    length2 = [sum((b - a) ** 2 for a, b in zip(V[k], V[k + 1])) for k in range(len(V) - 1)]
    cover = []
    seen = set()
    for k in range(len(V) - 1):
        c = [p for p in P if on_seg(p, V[k], V[k + 1]) and p not in seen]
        seen.update(c); cover.append(len(c))
    return dict(exc=exc, length=sum(float(x) ** 0.5 for x in length2), cover=cover,
                bbox=[(min(v[k] for v in V), max(v[k] for v in V)) for k in range(3)])


if __name__ == '__main__':
    fn = sys.argv[1]; nseg = 13
    classes = {}
    raw = 0
    for line in open(fn):
        tok = line.split()
        V = chain(tok, nseg); raw += 1
        assert verify(V), V
        classes.setdefault(canon(V), V)
    print(raw, 'raw chains, all verified;', len(classes), 'classes up to symmetry and reversal')
    out = []
    for key, V in sorted(classes.items(), key=lambda kv: stats(kv[1])['exc']):
        st = stats(V)
        print('exc', st['exc'], 'len %.2f' % st['length'], 'cover', ''.join(map(str, st['cover'])),
              ' -> '.join('(' + ','.join(str(c) for c in v) + ')' for v in key))
        out.append(dict(V=[[str(c) for c in v] for v in key], exc=str(st['exc']), length=st['length'], cover=st['cover']))
    json.dump(out, open(fn.replace('.txt', '.json'), 'w'), indent=0)
