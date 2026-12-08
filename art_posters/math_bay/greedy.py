"""Structured candidates for 19 <= n <= 30: delete vertices greedily from a regular N-gon, or add
vertices of the regular 2M-gon to the regular M-gon.  usage: greedy.py out.json"""
import sys, json, numpy as np
from math import comb
from subsets import table, count
res = {}
def cnt(S, T, stamp, tick): return count(np.array(sorted(S)), len(S), T, stamp, tick)
def put(n, c, N, S, how):
    if n not in res or c < res[n]['count']: res[n] = dict(N=N, n=n, count=int(c), S=sorted(int(s) for s in S), how=how, generic=comb(n, 4))
for N in (24, 30, 36, 42):
    T, npts = table(N); stamp = np.zeros(npts, np.int64); tick = [0]
    def c(S):
        tick[0] += 1; return cnt(S, T, stamp, tick[0])
    S = set(range(N)); put(N, c(S), N, S, 'regular')
    while len(S) > 13:                       # greedy deletion
        best = min(((c(S-{v}), v) for v in S)); S = S-{best[1]}; put(len(S), best[0], N, S, 'delete')
    if N % 2 == 0:
        S = set(range(0, N, 2))              # regular N/2-gon, add vertices
        while len(S) < min(N, 30):
            best = min(((c(S | {v}), v) for v in range(N) if v not in S)); S = S | {best[1]}; put(len(S), best[0], N, S, 'add')
    for n in sorted(res): print(N, n, res[n]['count'], res[n]['N'], res[n]['how'], flush=True)
    json.dump(res, open(sys.argv[1], 'w'))
