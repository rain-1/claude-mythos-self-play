import numpy as np, sys
# bisector-only strategies on triangles: state = angles; fold at vertex i halves angle i,
# keeps the other angle whose sine is smaller, factor = sin(hi)/(sin(hi)+sin(lo)) >= 1/2
def step(ang, i):
    a = ang[i]; o = [ang[j] for j in range(3) if j != i]
    lo, hi = (o[0], o[1]) if np.sin(o[0]) <= np.sin(o[1]) else (o[1], o[0])
    f = np.sin(hi)/(np.sin(hi)+np.sin(lo))
    return (a/2, lo, np.pi - a/2 - lo), f
best = {}
def dfs(ang, prod, path, N):
    k = len(path)
    if k not in best or prod < best[k][0]: best[k] = (prod, path)
    if k == N: return
    for i in range(3):
        if i > 0 and k == 0: continue
        nxt, f = step(ang, i)
        if all((j in best) and prod*f*0.5**(j-k-1) > best[j][0]*1.0000001 for j in range(k+1, N+1)): continue
        dfs(nxt, prod*f, path+(i,), N)
N = int(sys.argv[1])
dfs((np.pi/3,)*3, 1.0, (), N)
for k in range(1, N+1):
    p, path = best[k]
    ang = (np.pi/3,)*3
    for i in path: ang, _ = step(ang, i)
    print(k, '%.12f' % p, 'c_k=%.9f' % (p*2**k), ''.join(map(str, path)), np.round(np.degrees(ang), 4))
