import json,sys,math
def stats(d):
    n=d['n']; B=[(tuple(a),tuple(b)) for a,b in d['beams']]; cov={}; rows=[]
    for a,b in B:
        dx,dy=b[0]-a[0],b[1]-a[1]; g=math.gcd(abs(dx),abs(dy)); v=(dx//g,dy//g); r=max(abs(v[0]),abs(v[1]))
        for t in range(1,g+1): p=(a[0]+t*v[0],a[1]+t*v[1]); cov[p]=cov.get(p,0)+1
        rows.append((a,b,v,g,(n-1)//r))
    nxt=dict(B); seen=set(); cyc=[]
    for a in nxt:
        if a in seen: continue
        c=[]; b=a
        while b not in seen: seen.add(b); c.append(b); b=nxt[b]
        cyc.append(c)
    return rows,cov,cyc
if __name__=="__main__":
    d=json.load(open(sys.argv[1])); rows,cov,cyc=stats(d)
    for r in sorted(rows,key=lambda r:-r[3]): print(r)
    print('sum k',sum(r[3] for r in rows),'mult',sorted(cov.values(),reverse=True)[:12],'max at',[p for p,c in cov.items() if c==max(cov.values())])
    print('cycles',[len(c) for c in cyc]); print('k=1 beams',[r for r in rows if r[3]==1])
