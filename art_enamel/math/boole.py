"""MO 518409 (R. Graham): is the orbit of 2 under f(x)=x-1/x bounded?
Rigorous ball arithmetic (python-flint arb).  Prints records of |x_n| and of closeness to 0."""
import sys, json, time
from flint import arb, ctx
N=int(float(sys.argv[1])); prec=int(sys.argv[2]); ctx.prec=prec
x=arb(2); recmax=[]; recmin=[]; mx=2.0; mn=2.0
keep=int(sys.argv[3]) if len(sys.argv)>3 else 20000
orbit=[2.0]; t=time.time(); flips=0
for n in range(1,N+1):
    x=x-1/x
    v=float(x.mid()); a=abs(v)
    if n<=keep: orbit.append(v)
    if a>mx: mx=a; recmax.append((n,v))
    if a<mn: mn=a; recmin.append((n,v))
    if n%1000000==0:
        rb=float(x.rad().log()) if x.rad()>0 else -1e9; print(n, "log rad",rb, "max",mx,"min",mn, round(time.time()-t), flush=True)
        if not rb<-70: print("PRECISION LOST"); break
print("final log radius", float(x.rad().log()) if x.rad()>0 else None)
json.dump(dict(N=n,prec=prec,recmax=recmax,recmin=recmin,orbit=orbit),open(f"boole_{sys.argv[1]}.json","w"))
print("records max:",recmax); print("records min:",recmin)
