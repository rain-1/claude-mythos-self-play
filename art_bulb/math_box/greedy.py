"""Greedy quiet chain: start from a base, repeatedly add the smallest larger x keeping the set quiet."""
import sys, itertools, time, json
from euclid import win, memo
def ok_add(S, x):
    # all subsets containing x, small ones first (cheap refutations first)
    for k in range(0, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sub) + (x,)): return False
    return True
S = tuple(int(a) for a in sys.argv[1].split(',')); X = int(sys.argv[2]); t0 = time.time()
step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
x = S[-1] + 1
found = []
while x <= X:
    if x % step == 0 and ok_add(S, x):
        found.append(x); print('quiet:', S + (x,), 'states', len(memo), round(time.time() - t0), 's', flush=True)
    x += 1
print('base', S, 'all quiet extensions up to', X, ':', found, 'states', len(memo), round(time.time() - t0), 's')
