"""Is {1, 2, ..., 2^(j-1), x} quiet exactly when 2^j divides x?"""
import sys, itertools, time
from euclid import win, memo
def quiet(S):
    for k in range(1, len(S) + 1):
        for sub in itertools.combinations(S, k):
            if win(tuple(sorted(sub))): return False
    return True
j = int(sys.argv[1]); X = int(sys.argv[2]); t0 = time.time()
base = tuple(2 ** i for i in range(j))
good = []
for x in range(base[-1] + 1, X + 1):
    if quiet(base + (x,)): good.append(x)
    if x % 16 == 0: print(j, x, 'quiet x so far:', good, len(memo), round(time.time() - t0), flush=True) if j >= 4 else None
print('j', j, 'base', base, 'x<=', X, 'quiet x:', good)
print('   multiples of', 2 ** j, ':', [x for x in range(2 ** j, X + 1, 2 ** j)], 'equal:', good == [x for x in range(2 ** j, X + 1, 2 ** j)])
