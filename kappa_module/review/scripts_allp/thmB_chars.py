"""Own check of Theorem B: for every Young subgroup S_mu of S_r, graded dim of Q_r^{S_mu} = C[t]^{S_mu}/sum_j L_j C[t]^{S_mu} vs q-multinomial.
Invariants under all Young subgroups determine the S_r character. Uses only j=1,2 (L_1,L_2 generate) in mode 'gen2', all j<=d otherwise."""
import sys, itertools, time
from collections import defaultdict
P=2147483629
def parts(n,m=None):
    if m is None: m=n
    if n==0: yield (); return
    for a in range(min(n,m),0,-1):
        for r in parts(n-a,a): yield (a,)+r
def pol_mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def series(mu,r,top):
    # prod_{i<=r}(1-q^i)/prod_parts prod_{i<=m}(1-q^i)
    s=[1]+[0]*top
    for i in range(1,r+1):
        for d in range(top,i-1,-1): s[d]-=s[d-i]
    for m in mu:
        for i in range(1,m+1):
            for d in range(i,top+1): s[d]+=s[d-i]
    return s
def orbs(mu,d):
    """S_mu orbits of monomials of degree d: tuple of partitions (sorted tuples, len m)"""
    def plen(n,m,mx):
        if m==0:
            if n==0: yield ()
            return
        for a in range(min(n,mx),-1,-1):
            if a*m<n: break
            for r in plen(n-a,m-1,a): yield (a,)+r
    def go(i,d):
        if i==len(mu):
            if d==0: yield ()
            return
        for e in range(d+1):
            for x in plen(e,mu[i],e):
                for r in go(i+1,d-e): yield (x,)+r
    return list(go(0,d))
def rank(rows,n):
    piv={}; rk=0
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        while r:
            c=min(r)
            if c not in piv:
                iv=pow(r[c],P-2,P); piv[c]={k:v*iv%P for k,v in r.items()}; rk+=1; break
            f=r[c]
            for k,v in piv[c].items():
                x=(r.get(k,0)-f*v)%P
                if x: r[k]=x
                else: r.pop(k,None)
        if rk==n: break
    return rk
def stab(x):
    from math import factorial
    s=1
    for b in x:
        for _,g in itertools.groupby(b): s*=factorial(len(list(g)))
    return s
def test(mu,js):
    r=sum(mu); top=r*(r-1)//2+2; want=series(mu,r,top); got=[]
    for d in range(top+1):
        B=orbs(mu,d); ix={b:i for i,b in enumerate(B)}; rows=[]
        for j in (range(1,d+1) if js is None else [j for j in js if j<=d]):
            for x in orbs(mu,d-j):
                # act on symmetrised monomial sum_{sigma in S_mu} sigma(x): L_j -> sum_i (x_i+j+1) monomial(x_i+j), resymmetrised (full group sums)
                o=defaultdict(int)
                for bi,b in enumerate(x):
                    for i in range(len(b)):
                        nb=tuple(sorted(b[:i]+(b[i]+j,)+b[i+1:],reverse=True)); o[ix[x[:bi]+(nb,)+x[bi+1:]]]+=b[i]+j+1
                rows.append(o)
        got.append(len(B)-rank(rows,len(B)))
    return got==want,sum(got),got
if __name__=="__main__":
    r=int(sys.argv[1]); t=time.time()
    for mu in parts(r):
        if len(sys.argv)>2 and len(mu)>int(sys.argv[2]): continue
        ok,s,g=test(mu,(1,2)); print(mu,ok,s,g if len(g)<14 else '',f"{time.time()-t:.1f}s",flush=True)
