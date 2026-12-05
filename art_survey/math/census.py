"""How many islands?  Counts of components of the 2-isogeny graph on the j-line of F_p."""
import sys; sys.path.insert(0, 'math')
from volcano import components
from sympy import primerange
print("    p  p%24  rocks  (p-rocks*3)  pairs  volcanoes  islands  islands-p/2   deepest  widest rim")
rows = []
for p in primerange(1000, 6200):
    if p % 7 != 3 and p not in (3329, 3881, 2027): continue      # a thin sample
    comps, _ = components(p)
    rocks = sum(1 for c in comps if c['n'] == 1)
    pairs = sum(1 for c in comps if c['n'] == 2)
    vol = len(comps) - rocks - pairs
    rows.append((p, rocks, pairs, vol, len(comps)))
    print("%5d  %3d  %5d  %4d  %7d  %6d  %8d  %9.1f  %8d  %6d" % (p, p % 24, rocks, p - 3 * rocks, pairs, vol, len(comps),
          len(comps) - p / 2, max(c['depth'] for c in comps), max(len(c['rim']) for c in comps)))
