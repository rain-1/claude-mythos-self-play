import sys; sys.path.insert(0,'math')
from volcano import components
from sympy import primerange
for p in primerange(1500, 4200):
    if p % 8 != 1: continue
    comps,_ = components(p)
    big = sorted([(k['depth'], len(k['rim']), k['n']) for k in comps if k['n']>=12 and not (k['depth']==2 and len(k['rim'])<=2)], reverse=True)
    maxrim = max(len(k['rim']) for k in comps); maxd = max(k['depth'] for k in comps)
    if maxd>=3 and maxrim>=12: print(p, 'maxd',maxd,'maxrim',maxrim, big[:14])
