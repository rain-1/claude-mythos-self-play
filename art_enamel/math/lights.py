"""MO 516565: C_p = even patterns of p lights; a field iff 2 is a primitive root mod p.
Patterns are bitmasks (bit i = light i).  Product = XOR-convolution mod p."""
import sys, itertools, json
from sympy import factorint, primerange, n_order
def mul(a,b,p):
    full=(1<<p)-1; r=0; i=0
    while b:
        if b&1: r^=((a<<i)|(a>>(p-i)))&full
        b>>=1; i+=1
    return r
def power(a,e,p,one):
    r=one
    while e:
        if e&1: r=mul(r,a,p)
        a=mul(a,a,p); e>>=1
    return r
def mirror(a,p):  # i -> -i
    r=a&1
    for i in range(1,p):
        if a>>i&1: r|=1<<(p-i)
    return r
def rot(a,j,p):
    full=(1<<p)-1; j%=p
    return ((a<<j)|(a>>(p-j)))&full
def is_sym(a,p):
    m=mirror(a,p); return any(rot(m,j,p)==a for j in range(p))
def study(p, verbose=True):
    N=2**(p-1)-1; one=((1<<p)-1)^1
    qs=list(factorint(N).keys())
    def gen(a): return all(power(a,N//q,p,one)!=one for q in qs)
    # necklaces of 4-subsets: fix 0 in the set, canonical = min rotation
    seen=set(); tot=0; g=0; sym=0; first=None
    for c in itertools.combinations(range(1,p),3):
        a=1|sum(1<<i for i in c)
        can=min(rot(a,j,p) for j in range(p))
        if can in seen: continue
        seen.add(can); tot+=1
        s=is_sym(a,p); sym+=s
        ok=gen(a)
        assert not (ok and s)
        if ok:
            g+=1
            if first is None: first=(0,)+c
    # rotations: A generator => x^j A generator?  count all C(p,4) patterns
    allg=0
    for can in seen:
        for j in range(p): allg+=gen(rot(can,j,p))
    from sympy import totient, binomial
    phi=int(totient(N)); m=(p-1)//2; H=p*(2**m-1)
    return dict(p=p, necklaces=tot, sym_necklaces=sym, gen_necklaces_rep0=g, patterns=int(binomial(p,4)), gen_patterns=allg,
                frac=allg/int(binomial(p,4)), phi_over_N=phi/N, phi_over_nonsym=phi/(N-H), first=first)
if __name__=="__main__":
    out=[]
    for p in primerange(7,int(sys.argv[1]) if len(sys.argv)>1 else 70):
        if n_order(2,p)!=p-1: continue
        r=study(p); out.append(r); print(r, flush=True)
    json.dump(out,open("four_lights.json","w"))
