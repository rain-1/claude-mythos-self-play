"""Subtractive Euclid game (MO 401753). Position = multiset of positive integers.
Move: pick a >= b, replace a by a-b (or delete one copy if a == b). No move from a singleton.
win(pos) = True if the player to move wins (N-position); P-position otherwise."""
import sys, itertools
sys.setrecursionlimit(1000000)
memo = {}
def moves(pos):
    out = set(); n = len(pos)
    for i in range(n):
        for j in range(i):
            a, b = pos[i], pos[j]          # sorted ascending: a >= b
            rest = pos[:j] + pos[j+1:i] + pos[i+1:]
            if a == b: out.add(tuple(sorted(rest + (b,))))
            else: out.add(tuple(sorted(rest + (b, a - b))))
    return out
def win(pos):
    r = memo.get(pos)
    if r is None:
        r = False
        for m in moves(pos):
            if not win(m): r = True; break
        memo[pos] = r
    return r
def allP(S):
    for k in range(1, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sub)): return sub
    return None
if __name__ == '__main__':
    print('powers of 2 to 32:', allP((1,2,4,8,16,32)))
    print('{1,2,8,16,64} N?', win((1,2,8,16,64)))
    print('states', len(memo))
