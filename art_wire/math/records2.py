# Which terms of the greedy sequence a_n (1,2,4,5,10,...) are records, a_n = m(n)?
# m(n) exact for n<=43 (OEIS A003002/A065825).  For n>=44: upper bounds on m(n) from
#  (i) verified sets in Wroblewski's database, (ii) monotonicity, (iii) the split rule
#  m(x+y) <= 2 L_x - 1 + L_y  (L_x >= L_y), and for all large n (iv) the product sequence B = X (x) S.
import json
from records import stan, m, db
NMAX=6000
a=stan(NMAX+5)
INF=10**9
ub=[INF]*(NMAX+1)
for k,v in db.items():
    if k<=NMAX: ub[k]=min(ub[k],v)
for n in range(1,44): ub[n]=m[n]
def mono():
    for n in range(NMAX-1,0,-1): ub[n]=min(ub[n],ub[n+1])
mono()
for rnd in range(3):
    for x in range(1,NMAX):
        if ub[x]>=INF: continue
        for y in range(1,min(x,NMAX-x)+1):
            if ub[y]<=ub[x]:
                v=2*ub[x]-1+ub[y]
                if v<ub[x+y]: ub[x+y]=v
    mono()
bad=[n for n in range(33,NMAX+1) if ub[n]>=a[n-1]]
print('n in 33..%d with no certified beat:'%NMAX,bad[:20],len(bad))
# product sequence from the verified 128-set
X=json.load(open('verified_db.json'))['128'][1]; L=X[-1]-X[0]+1; X=[x-X[0]+1 for x in X]
M=2*L-1
D=max(X[j]-a[j] for j in range(128))
print('L',L,'M',M,'3^7',3**7,'max_j (x_j - a_j) =',D)
S0=[t-1 for t in a]
i0=next(i for i in range(len(S0)) if (3**7-M)*S0[i]>D)
print('b_n<a_n for all n >',128*i0,'(i0=%d, s_i0=%d)'%(i0,S0[i0]))
# last failure of b_n<a_n by direct check
B=[X[j]+M*S0[i] for i in range(40) for j in range(128)]
fails=[n for n in range(1,len(B)+1) if B[n-1]>=a[n-1]]
print('direct: last n with b_n >= a_n:',fails[-1],' number of failures',len(fails))
json.dump({'ub':ub[:1100],'a':a[:1100]},open('ub.json','w'))
