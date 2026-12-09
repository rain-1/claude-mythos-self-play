"""All quiet sets base ∪ T with T inside {step, 2 step, ..} up to M (DFS)."""
import sys, itertools, time, json
from euclid import win, memo
base = tuple(int(a) for a in sys.argv[1].split(',')); M = int(sys.argv[2]); step = int(sys.argv[3]); t0 = time.time()
def ok_add(S, x):
    for k in range(0, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sub) + (x,)): return False
    return True
res = {}
def dfs(S, lo):
    res.setdefault(len(S), []).append(S)
    if len(S) >= len(base) + 3: print('BIG', S, flush=True)
    for x in range(lo, M + 1, step):
        if ok_add(S, x): dfs(S + (x,), x + step)
dfs(base, (base[-1] // step + 1) * step)
for k in sorted(res): print('size', k, 'count', len(res[k]), res[k] if len(res[k]) <= 60 else res[k][:60])
print('states', len(memo), round(time.time() - t0), 's')
json.dump({str(k): v for k, v in res.items()}, open('above_%s_%d.json' % ('_'.join(map(str, base)), M), 'w'))
