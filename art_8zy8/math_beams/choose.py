import json,math,collections
from stats import stats
d=json.load(open('enum_D7.json')); A=d['all']; n=7
print(len(A))
ones=collections.Counter(); cands=[]; lens=collections.Counter(); alld=collections.Counter()
for seg in A:
    rows,cov,cyc=stats({'n':n,'beams':seg})
    k1=sum(1 for r in rows if r[3]==1); ones[k1]+=1; lens[tuple(sorted((r[3] for r in rows),reverse=True))]+=1
    for r in rows: alld[max(abs(r[2][0]),abs(r[2][1]))]+=1
    if len(cyc)==1:
        L=[tuple(a) for a,b in seg]; q=[0,0,0,0]
        for x,y in L: q[(x>3)+2*(y>3)]+= (x!=3 and y!=3)
        mx=sum(x for x,y in L)/17-3; my=sum(y for x,y in L)/17-3
        inner=sum(1 for x,y in L if 0<x<6 and 0<y<6)
        cands.append((mx*mx+my*my, max(q)-min(q), -inner, k1, seg))
print('k=1 beams distribution',sorted(ones.items())); print('length multisets',lens.most_common(6)); print('dir sup-norm usage',sorted(alld.items()))
cands.sort(key=lambda t:(t[1],t[0]))
for i,c in enumerate(cands[:6]):
    print(i,c[:4]); json.dump({'n':7,'beams':c[4]},open(f'cand{i}.json','w'))
