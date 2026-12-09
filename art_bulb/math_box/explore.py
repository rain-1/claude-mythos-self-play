import sys, time, itertools, functools
from euclid import win, moves, memo
@functools.lru_cache(None)
def tree(pos):
    ms = moves(pos)
    return 1 + sum(tree(m) for m in ms)
@functools.lru_cache(None)
def depth(pos):
    ms = moves(pos)
    return 1 + max(depth(m) for m in ms) if ms else 0
for S in [(1,2),(1,2,4),(1,2,3),(2,3,5),(1,2,4,8),(3,5,7),(1,3,5),(2,3,4),(1,2,3,4),(3,4,5),(1,2,5),(4,5,6),(5,7,9)]:
    print(S, 'N' if win(S) else 'P', 'tree', tree(S), 'depth', depth(S), 'branch', len(moves(S)))
# hereditary-P sets in [1..M]: DFS, elements increasing
M = int(sys.argv[1]); t0 = time.time()
best = []; count = {}
def ok_add(S, x):
    for k in range(0, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sub) + (x,)): return False
    return True
maximal = []
def dfs(S, lo):
    global best
    ext = False
    for x in range(lo, M + 1):
        if ok_add(S, x):
            ext = True
            dfs(S + (x,), x + 1)
    count[len(S)] = count.get(len(S), 0) + 1
    if len(S) > len(best): best = S; print('best', S, round(time.time() - t0), 's', flush=True)
    if not ext and len(S) >= 5: maximal.append(S)
dfs((), 1)
print('M', M, 'count by size', count, 'states', len(memo), round(time.time() - t0), 's')
print('maximal size>=5:', [m for m in maximal if len(m) >= len(best) - 0])
