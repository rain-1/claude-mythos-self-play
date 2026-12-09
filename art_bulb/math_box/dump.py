"""All quiet sets (every non-empty subset a second-player win) inside {1..M}, written to quiet_M.json"""
import sys, json, itertools, time
from math import gcd
from functools import reduce
from euclid import win, memo
M = int(sys.argv[1]); t0 = time.time(); out = []
def ok_add(S, x):
    for k in range(0, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sub) + (x,)): return False
    return True
def dfs(S, lo):
    if len(S) >= 4: out.append(S)
    for x in range(lo, M + 1):
        if ok_add(S, x): dfs(S + (x,), x + 1)
dfs((), 1)
prim = [s for s in out if reduce(gcd, s) == 1]
json.dump(dict(M=M, states=len(memo), seconds=round(time.time() - t0), quiet_ge4=out), open(f'quiet_{M}.json', 'w'))
for k in (4, 5, 6, 7):
    P = [s for s in prim if len(s) == k]
    print(k, 'all', sum(1 for s in out if len(s) == k), 'primitive', len(P))
    if k >= 5: print(P)
