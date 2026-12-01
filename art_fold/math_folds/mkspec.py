import numpy as np, json, glob
from fastfold import area
import folds
def reps(n, tol=2e-6, maxn=40):
    rows = np.vstack([np.load(f) for f in sorted(glob.glob(f'fbest_{n}_*.npy'))])
    rows = rows[np.argsort(rows[:, 0])]
    out = []
    for r in rows:
        if r[0] > 5: continue
        if all(abs(r[0]-o[0]) > tol for o in out): out.append(r)
    # count basin sizes
    cnt = [int(np.sum(np.abs(rows[:, 0]-o[0]) <= tol)) for o in out]
    return out[:maxn], cnt[:maxn], len(rows)
if __name__ == '__main__':
    for n in (2, 3, 4):
        try: o, c, N = reps(n)
        except Exception as e: print(n, e); continue
        print(n, N, [(round(float(r[0]), 7), k) for r, k in zip(o, c)][:30])
