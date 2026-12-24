"""Reviewer's test.  B = C[x_n^m, theta_n^a : n>=1]/(x(t)^2).  Full Spin(10), no reduction, weight space by weight space.
K = invariants of kappa_j (j>=1, all 16 components) and L_j (j>=1).   H = the same with kappa_0 added.
Expected if 'flat': sum over levels of dim K_nu[w] = weight multiplicity of w in Lambda(16_theta) x U(L)^*_nu ;  H: in U(L)^*_nu.
Usage: kext.py nu2 LMAX mode(K|H) w1..w5 (doubled weights)"""
import sys,itertools,ctypes,time
from collections import defaultdict
from functools import lru_cache
import numpy as np
P=1048573
lib=ctypes.CDLL('./librank2.so')
def rank2(rows1,rows2,nc):
    rows=rows1+rows2; ptr=[0]; idx=[]; val=[]
    for r in rows:
        for k,v in r.items():
            v%=P
            if v: idx.append(k); val.append(v)
        ptr.append(len(idx))
    ptr=np.array(ptr,dtype=np.int64); idx=np.array(idx,dtype=np.int32); val=np.array(val,dtype=np.int64); out=(ctypes.c_int*2)()
    lib.rank2(len(rows),len(rows1),nc,ptr.ctypes.data_as(ctypes.c_void_p),idx.ctypes.data_as(ctypes.c_void_p),val.ctypes.data_as(ctypes.c_void_p),ctypes.c_int64(P),out)
    r0=out[0] if rows1 else 0
    return r0,out[1]
# vectors E_mu, mu=(a,sg); Gamma(E_{+a})=b_a^dag, Gamma(E_{-a})=b_a.  x = sum x[mu]E_mu, function x[mu] has weight -mu
MU=[(a,s) for a in range(5) for s in (1,-1)]
def wtv(mu): return tuple(-2*mu[1] if i==mu[0] else 0 for i in range(5))
KET=list(itertools.product((1,-1),repeat=5))
TH=[s for s in KET if s.count(1)%2==1]   # theta kets; function weight -s has odd number of minus signs
KA=[s for s in KET if s.count(1)%2==0]
def wts(s): return tuple(-x for x in s)
def gam(mu,s):
    a,sg=mu
    if s[a]==sg: return None
    f=(-1)**sum(1 for b in range(a) if s[b]==1); t=list(s); t[a]=sg; return tuple(t),f
# pairing <psi,chi>=sum psi_s chi_{-s} c(s) with <G(v)psi,chi>=eps <psi,G(v)chi>: solve c by propagation, eps=+1 (checked)
def pairing(eps):
    c={KET[0]:1}; todo=[KET[0]]
    while todo:
        s=todo.pop()
        for mu in MU:
            r=gam(mu,s)
            if not r: continue
            t,f=r                       # G|s>=f|t>;  <G s, -t> = f c(t);  <s,G(-t)> : G|-t>=f2|-s> -> f2 c(s)
            r2=gam(mu,tuple(-x for x in t)); assert r2 and r2[0]==tuple(-x for x in s)
            v=eps*r2[1]*c[s]*f
            if t in c: 
                if c[t]!=v: return None
            else: c[t]=v; todo.append(t)
    return c
C=pairing(1) or pairing(-1); assert C
# generators encoded: ('x',n,mu) and ('t',n,s) -> sort keys
XI={mu:i for i,mu in enumerate(MU)}; TI={s:i for i,s in enumerate(TH)}
# monomial: (xs sorted tuple of (n,i), ts sorted tuple of (n,i))
def d_theta(n,i,j,kap):   # coefficient functions of (xslash kappa)_s at mode n: x_{n-j}
    s=TH[i]; a=n-j; out=[]
    if a<1: return out
    for mu in MU:
        # component s of G(mu)|kap>
        r=gam(mu,kap)
        if r and r[0]==s: out.append((r[1],(a,XI[mu])))
    return out
def biv(j,kap):           # Q x[mu]_n = - 2 sum <xslash kap, G(E_-mu) d theta>, list per mu of (coef, nu(x index), theta index)
    out={}
    for mu in MU:
        L=[]; mm=(mu[0],-mu[1])
        for nu in MU:
            r=gam(nu,kap)
            if not r: continue
            u,f=r                          # (xslash kap)_u = f x[nu]
            # <psi,G chi> = sum_s chi_s' ... need G(mm)|s'> = f2 |-u>
            for i,s in enumerate(TH):
                r2=gam(mm,s)
                if r2 and r2[0]==tuple(-x for x in u): L.append((-2*f*r2[1]*C[u],XI[nu],i))
        out[XI[mu]]=L
    return out
BIV={k:biv(0,k) for k in KA}
def insx(xs,g): return tuple(sorted(xs+(g,)))
def inst(ts,g):           # g placed at the front, then sorted: sign
    if g in ts: return None
    k=sum(1 for h in ts if h<g); return tuple(sorted(ts+(g,))),(-1)**k
def Q(mon,j,kap):
    xs,ts=mon; o=defaultdict(int)
    for k,(n,i) in enumerate(ts):
        for f,g in d_theta(n,i,j,kap): o[(insx(xs,g),ts[:k]+ts[k+1:])]+=f*(-1)**k
    seen={}
    for g in set(xs):
        m=xs.count(g); l=list(xs); l.remove(g); rest=tuple(l); n,i=g
        for f,nu,ti in BIV[kap][i]:
            for a in range(1,n-j):         # x_a, kappa_j, dtheta mode b=n-j-a>=1
                b=n-j-a
                r=inst(ts,(b,ti))
                if r: o[(insx(rest,(a,nu)),r[0])]+=m*f*b*r[1]
    return o
def Lj(mon,j):
    xs,ts=mon; o=defaultdict(int)
    for g in set(xs):
        n,i=g
        if n-j>=1: l=list(xs); l.remove(g); o[(insx(tuple(l),(n-j,i)),ts)]+=xs.count(g)*n
    for k,(n,i) in enumerate(ts):
        if n-j>=1:
            r=inst(ts[:k]+ts[k+1:],(n-j,i))
            if r: o[(xs,r[0])]+=(n-j)*(-1)**k*r[1]
    return o
@lru_cache(None)
def xm(a,l):
    out=defaultdict(list)
    def rec(k,left,start,cur,w):
        if k==0:
            if left==0: out[w].append(tuple(cur))
            return
        for n in range(1,left-(k-1)+1):
            for i in range(10):
                if (n,i)<start: continue
                if n*k>left: return
                v=wtv(MU[i]); rec(k-1,left-n,(n,i),cur+[(n,i)],tuple(p+q for p,q in zip(w,v)))
    rec(a,l,(0,0),[],(0,)*5); return out
@lru_cache(None)
def tm(b,l):
    out=defaultdict(list)
    def rec(k,left,start,cur,w):
        if k==0:
            if left==0: out[w].append(tuple(cur))
            return
        for n in range(max(1,start[0]),left//k+1):
            for i in range(16):
                if (n,i)<=start: continue
                v=wts(TH[i]); rec(k-1,left-n,(n,i),cur+[(n,i)],tuple(p+q for p,q in zip(w,v)))
    rec(b,l,(0,-1),[],(0,)*5); return out
@lru_cache(None)
def basis(nu2,l,w):
    out=[]
    for a in range(nu2//2+1):
        b=nu2-2*a
        for lx in range(a,l-b+1):
            X=xm(a,lx); T=tm(b,l-lx)
            if len(X)<len(T):
                for wx,ms in X.items():
                    t=T.get(tuple(p-q for p,q in zip(w,wx)))
                    if t: out+=[(m,u) for m in ms for u in t]
            else:
                for wt,us in T.items():
                    m=X.get(tuple(p-q for p,q in zip(w,wt)))
                    if m: out+=[(y,u) for y in m for u in us]
    return out,{m:i for i,m in enumerate(out)}
@lru_cache(None)
def ideal(nu2,l,w):       # rows: c_n * monomials, c_n=sum_{a+b=n} x_a.x_b, x.x=sum_a x[a]x[-a]
    rows=[]
    if nu2<4: return rows
    ix=basis(nu2,l,w)[1]
    for n in range(2,l+1):
        for (xs,ts) in basis(nu2-4,l-n,w)[0]:
            o=defaultdict(int)
            for a in range(1,n):
                for e in range(5): o[ix[(insx(insx(xs,(a,XI[(e,1)])),(n-a,XI[(e,-1)])),ts)]]+=1
            rows.append(o)
    return rows
@lru_cache(None)
def dimI(nu2,l,w):
    R=ideal(nu2,l,w); return rank2([],R,len(basis(nu2,l,w)[0]))[1] if R else 0
def dimker(nu2,l,w,mode,nokap=False,maxn=9000):
    src=basis(nu2,l,w)[0]
    if not src: return 0,0
    js=(0,) if mode=='H' else (1,2)
    blocks=[]
    for j in js:
        if l-j<0: continue
        for kap in KA:
            wt=tuple(p-q for p,q in zip(w,wts(kap)))      # kappa function weight = wts(kap)
            blocks.append(('Q',j,kap,nu2+1,l-j,wt))
    for j in (1,2): blocks.append(('L',j,None,nu2,l-j,w))
    # rank of direct sum: do it block by block with a shrinking kernel would need vectors; here one matrix
    off=0; R1=[]; R2=[defaultdict(int) for _ in src]
    for typ,j,kap,n2,lt,wt in blocks:
        if lt<0: continue
        bt,ix=basis(n2,lt,wt)
        if not bt: 
            continue
        for r in ideal(n2,lt,wt): R1.append({k+off:v for k,v in r.items()})
        for i,m in enumerate(src):
            for k,v in (Q(m,j,kap) if typ=='Q' else Lj(m,j)).items(): R2[i][ix[k]+off]+=v
        off+=len(bt)
    if off==0: return len(src)-dimI(nu2,l,w),len(src)
    r0,r1=rank2(R1,R2,off)
    return len(src)-(r1-r0)-dimI(nu2,l,w),len(src)
# expected multiplicities at q=1
def expected(nu2,mode):
    VW=[wtv(m) for m in MU]; th=[wts(s) for s in TH]; ch=[wts(s) for s in KA]
    U={0:{(0,)*5:1}}
    for n in range(1,nu2+1):
        o=defaultdict(int)
        for d,W,c in ((2,VW,1),(3,ch,1),(5,th,-1),(6,VW,-1),(8,[(0,)*5],1)):
            if n-d in U:
                for a,m in U[n-d].items():
                    for b in W: o[tuple(p+q for p,q in zip(a,b))]+=c*m
        U[n]={a:m for a,m in o.items() if m}
    if mode=='H': return U[nu2]
    lam={0:{(0,)*5:1}}
    for s in th:
        new=defaultdict(lambda:defaultdict(int))
        for d,f in lam.items():
            for a,m in f.items():
                new[d][a]+=m
                if d+1<=nu2: new[d+1][tuple(p+q for p,q in zip(a,s))]+=m
        lam=new
    o=defaultdict(int)
    for d in range(nu2+1):
        for a,m in lam[d].items():
            for b,k in U[nu2-d].items(): o[tuple(p+q for p,q in zip(a,b))]+=m*k
    return o
if __name__=="__main__":
    nu2,LM,mode=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; 
    ws=[tuple(map(int,sys.argv[4:9]))] if len(sys.argv)>4 else None
    ex=expected(nu2,mode)
    if ws is None: ws=sorted(w for w in ex if all(w[i]>=w[i+1] for i in range(4)) and w[3]>=-w[4])
    for w in ws:
        t=time.time(); row={}; mx=0
        for l in range(1,LM+1):
            d,n=dimker(nu2,l,w,mode); mx=max(mx,n)
            if d: row[l]=d
            if time.time()-t>float(100): row['stopped at']=l; break
        s=sum(v for k,v in row.items() if k!='stopped at')
        print("nu",nu2/2,mode,"w",tuple(x/2 for x in w),"by level",row,"sum",s,"expected at q=1",ex.get(w,0),"OK" if s==ex.get(w,0) else "DIFFERENT","maxdim",mx,f"{time.time()-t:.0f}s",flush=True)
