import numpy as np, laver, json
out={}
pers={}
for n in (20,22,24):
    per,flat,off,pos=laver.periods(n,900_000_000); pers[n]=per[:1<<20].copy(); 
    N=1<<n; lg=np.round(np.log2(per[1:])).astype(int)
    h=np.bincount(lg,minlength=n+1)
    print(n,'counts j=1,5,9,13,17:',h[[1,5,9,13,17]], 'frac by j mod 4:',[float(h[r::4].sum()/N) for r in range(4)])
    out[n]=h.tolist(); del flat
p=np.round(np.log2(pers[24][1:])).astype(int); q=np.round(np.log2(pers[22][1:])).astype(int)
print('rows<2^20 changed between n=22 and 24:',int((p!=q[:len(p)]).sum()))
print('log2 stable period rows 1..64:',p[:64].tolist())
for K in (4,8,12,16,20):
    print('rows 1..2^%d: hist of log2 period at n=24:'%K,np.bincount(p[:(1<<K)-1]).tolist())
# first row a with period exactly 32 at n=24, and smallest rows by exponent
for j in range(1,14):
    w=np.nonzero(p==j)[0]
    print(j,'smallest row:',int(w[0])+1 if len(w) else None,'count<2^20:',len(w))
json.dump(out,open('hist_big.json','w'))
