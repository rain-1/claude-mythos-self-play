import numpy as np, laver, sys, json
nmax=int(sys.argv[1]); prev=None; res={}
for n in range(2,nmax+1):
    per,flat,off,pos=laver.periods(n,min(3**n+10,1_900_000_000))
    if pos<0: print('cap',n); break
    N=1<<n
    if prev is not None:
        idx=np.nonzero(per[1:N//2+1]==2*prev[1:N//2+1])[0]+1
        res[n]=dict(D=len(idx),S=int(pos)+N,hist=np.bincount(np.round(np.log2(per[1:])).astype(int),minlength=n+1).tolist(),
                    newper=np.bincount(np.round(np.log2(per[idx])).astype(int),minlength=n+1).tolist())
        print(n,len(idx),res[n]['newper'],flush=True)
        if n<=0: print('   ',[(format(a,'0%db'%n),int(per[a])) for a in idx])
        if n>=14: np.save('doubling_rows_%d.npy'%n,idx)
        json.dump(res,open('doubling.json','w'))
    prev=per.copy(); del flat
