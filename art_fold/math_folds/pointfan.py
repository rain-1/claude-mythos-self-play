"""Fans through an arbitrary point O: fold on lines through O, halving the angle each time.
Limit constant c(O) = lim 2^n * area = (1/2) * Theta(O) * (Rmax^2 - Rmin^2),
Theta = angle the triangle subtends at O (2 pi inside), Rmin = dist(O, T), Rmax = farthest vertex."""
import numpy as np
from folds import tri
import folds
area = lambda p: folds.grid_area(p, N=2400)   # point counting by unfolding: safe for any number of overlapping pieces
T = tri()
def c_of(O):
    v = T - O; ang = np.arctan2(v[:, 1], v[:, 0]); R = np.hypot(v[:, 0], v[:, 1])
    # inside test
    cr = [np.cross(T[(i+1) % 3]-T[i], O-T[i]) for i in range(3)]
    if min(cr) > 1e-12: return 0.5*2*np.pi*R.max()**2
    # subtended angle = max pairwise angular difference (O outside or on boundary)
    th = max(abs((ang[i]-ang[j]+np.pi) % (2*np.pi) - np.pi) for i in range(3) for j in range(i))
    # distance to triangle
    dmin = 1e9
    for i in range(3):
        a, b = T[i], T[(i+1) % 3]; t = np.clip(np.dot(O-a, b-a)/np.dot(b-a, b-a), 0, 1); dmin = min(dmin, np.hypot(*(O-a-t*(b-a))))
    if min(cr) > -1e-12: dmin = 0
    return 0.5*th*(R.max()**2 - dmin**2)
xs = np.linspace(-3, 3, 301)
C = np.array([[c_of(np.array([x, y])) for x in xs] for y in xs])
i, j = np.unravel_index(np.argmin(C), C.shape)
print('grid min', C.min(), 'at', xs[j], xs[i], ' vertices', T.tolist(), ' 2pi/(3sqrt3)=', 2*np.pi/3/np.sqrt(3))
print('at vertex exactly', c_of(T[2]+np.array([0, 1e-9])), c_of(T[2]))
# finer around a vertex
best = 9
for dx in np.linspace(-0.05, 0.05, 201):
    for dy in np.linspace(-0.05, 0.05, 201):
        best = min(best, c_of(T[2]+np.array([dx, dy])))
print('min near vertex', best)
# check the formula against true folding for a point outside: O on the axis above the apex
def fan_through(O, n):
    v = T - O; ang = np.arctan2(v[:, 1], v[:, 0]); lo, hi = ang.min(), ang.max()
    p = []
    for k in range(n):
        mid = (lo+hi)/2; nx, ny = -np.sin(mid), np.cos(mid)
        th = np.arctan2(ny, nx); d = nx*O[0]+ny*O[1]
        p += [th, d]; hi = mid
    return area(p)
for O in (T[2]+np.array([0, 0.5]), T[2]+np.array([0.3, 0.4])):
    print('O', O, 'formula', c_of(O), 'folding 2^n A_n:', [round(fan_through(O, n)*2**n, 4) for n in (2, 4, 6, 8)])
