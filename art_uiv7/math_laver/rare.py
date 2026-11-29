import numpy as np, laver, json
res={}
for n in range(9,25):
    per,flat,off,pos=laver.periods(n,900_000_000); del flat
    N=1<<n; lg=np.round(np.log2(per[1:])).astype(int)
    r=np.nonzero((lg%4==1)&(lg>=5))[0]+1
    h=np.bincount(lg%4,minlength=4)
    res[n]=dict(count=int(len(r)),smallest=int(r[0]) if len(r) else None,frac=[float(x)/N for x in h],mean=float(lg.mean()))
    print(n,len(r),'smallest',res[n]['smallest'],'log2=%.2f'%(np.log2(r[0]) if len(r) else 0),[round(x,5) for x in res[n]['frac']],round(res[n]['mean'],5),flush=True)
json.dump(res,open('rare.json','w'),indent=1)
