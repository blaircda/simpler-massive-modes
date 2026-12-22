"""kappa-invariant module H: builder.  Reads NO data (no r9, no stored lifts, no S_k).

M = C[phi^(+-1), x_n (8v, n>=1), S_n (8s, n>=1)], light-cone slice of the chiral Green-Schwarz arcs
  x(t)^2 = 0,  delta theta = xslash kappa,  delta x^m = -(xslash kappa) gamma^m d theta,  d = t d/dt,  x in t C[[t]].
so(10) acts by derivations: e_a = phi d/dx_1^a (raising) and f_b (lowering):
  f_b phi = b.x_1
  f_b x   = b (x.x)/(2 phi t) + d(xi x) + c <S, bslash gamma dS>
  f_b S   = -(1/(2 phi t)) xslash bslash S + xi dS,      xi = -(1/phi) sum_{n>=2} (b.x_n) t^(n-1)/n.
c != 0 can be rescaled to any value (S -> s S); c = 0 is the split model (negative control).
H = so(10)-finite vectors of M.  Multiplicity of (N;lam) at level n = dim of so(8)-highest-weight polynomials in
x_{n>=2}, S_n of weight lam and depth n-1-N killed by f_{e1-e2}^(N-l2+1).  A kernel dimension, so >= 0 by construction.
Weights are doubled.  Ranks are mod a prime P < 2^20 (a mod-p kernel can only be too large, never too small).

Usage: kappa_module.py edge n1 n2 out.json [--c C] [--prime P] [--procs K]   (both spinor chiralities + singlet, N = l2)
       kappa_module.py all  n1 n2 out.json [...]                             (every dominant (N;lam))
"""
import argparse, ctypes, itertools, json, os, subprocess, time
from functools import lru_cache
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
P = int(os.environ.get("KAPPA_PRIME", "1048573"))

def _lib():
    so = os.path.join(HERE, "_build", "librank2.so"); src = os.path.join(HERE, "rank2.cpp")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(so), exist_ok=True); tmp = so + f".{os.getpid()}"
        subprocess.check_call(["g++", "-O3", "-march=native", "-shared", "-fPIC", src, "-o", tmp]); os.replace(tmp, so)
    return ctypes.CDLL(so)
L = _lib()
# weights doubled
V=[tuple((2*s if i==a else 0) for i in range(4)) for a in range(4) for s in (1,-1)]
def vec(a,s): return tuple(2*s if i==a else 0 for i in range(4))
KETS=[s for s in itertools.product((1,-1),repeat=4) if s.count(-1)%2==0]   # |s>, component eta_[s] has weight -s
KETSc=[s for s in itertools.product((1,-1),repeat=4) if s.count(-1)%2==1]
def neg(s): return tuple(-x for x in s)
# fermionic oscillator action on kets: psi_a lowers s_a from + to -, psi^dag_a raises
def psi(a,dag,s):
    if dag and s[a]==1: return None
    if (not dag) and s[a]==-1: return None
    sg=1
    for b in range(a):
        if s[b]==1: sg=-sg
    t=list(s); t[a]=-s[a]
    return tuple(t),sg
def comp(ops,s):
    """apply ops right-to-left; ops list of (a,dag)"""
    sg=1
    for a,d in reversed(ops):
        r=psi(a,d,s)
        if r is None: return None
        s,x=r; sg*=x
    return s,sg
# generators: ('y',j,wt) , ('e',i,ket)
def raising_maps():
    """so(8) simple raising ops as maps generator-> list of (gen,coef); mode independent"""
    out=[]
    for (a,b,sb) in [(0,1,-1),(1,2,-1),(2,3,-1),(2,3,1)]:
        # root e_a + sb*e_b : u=E_{sb*b}, v=E_{+a}; dy = u (v.y) - v (u.y)
        # component y^(mu) is coefficient of E_{-mu}; v.y = y^(+a); u.y = y^(sb*b)
        ym={vec(b,-sb):[(vec(a,1),1)], vec(a,-1):[(vec(b,sb),-1)]}
        em={}
        for s in KETS:
            r=comp([(b,sb==1),(a,True)],s)   # psi_b^(dag if sb=+1) psi_a^dag  |s> = sg |s'>
            if r: em.setdefault(r[0],[]).append((s,r[1]))   # (d eta)_[s'] += sg eta_[s]
        out.append((ym,em))
    return out
RM=raising_maps()
KEY=lambda g:(g[1],g[2])
def canon(ys,es):
    ys=tuple(sorted(ys,key=KEY)); es=list(es); sg=1
    # insertion sort sign
    for i in range(1,len(es)):
        j=i
        while j>0 and KEY(es[j-1])>KEY(es[j]): es[j-1],es[j]=es[j],es[j-1]; sg=-sg; j-=1
    for i in range(len(es)-1):
        if es[i]==es[i+1]: return None
    return (ys,tuple(es)),sg
inv=lambda a:pow(a%P,P-2,P)
# invariant pairing on 8s kets: B[s] = <s,-s>, fixed by so(8) invariance
def pairing():
    ops=[]
    for a in range(4):
        for b in range(a+1,4):
            for da in (0,1):
                for db in (0,1): ops.append([(a,bool(da)),(b,bool(db))])
    B={KETS[0]:1}; ch=True
    while ch:
        ch=False
        for o in ops:
            for s in KETS:
                r=comp(o,s)
                if not r: continue
                s1,g=r            # o|s>=g|s1>;  <o s, -s1> + <s, o(-s1)> = 0
                r2=comp(o,neg(s1))
                assert r2 and r2[0]==neg(s)
                if s in B and s1 not in B: B[s1]=-B[s]*r2[1]*g; ch=True
                elif s in B and s1 in B: assert B[s1]*g+B[s]*r2[1]==0
    assert len(B)==8 and all(B[s]==B[neg(s)] for s in B)
    return B
B=pairing()
TOP=vec(0,1); BOT=vec(0,-1)
def mats_bx():      # (1/2) bslash xslash : component s1 <- list (s, mu, c): x^(mu) S_[s] c
    m={}
    for s in KETS:
        for a in range(4):
            for sgn in (1,-1):
                r=comp([(0,True),(a,sgn==-1)],s)
                if r: m.setdefault(r[0],[]).append((s,vec(a,sgn),r[1]))
    return m
MB=mats_bx()
def bil():          # <S, bslash gamma(E_mu) S'> /2 : mu -> list (s_left, s_right, c)
    out={}
    for mu in V:
        a=[i for i in range(4) if mu[i]][0]; dag=mu[a]>0
        for s in KETS:
            r=comp([(0,True),(a,dag)],s)
            if r: out.setdefault(mu,[]).append((neg(r[0]),s,r[1]*B[neg(r[0])]))
    return out
BIL=bil()
def F_ops(c,x1):
    """x1: keep x_1 terms (needed when power>1). phi handled via tracking N only when x1 (phi=1; dphi separately)"""
    lo=1 if x1 else 2
    def dy(g):
        _,n,mu=g; out=[]
        for r in range(lo,n+2-lo):
            s=n+1-r
            if mu==BOT:
                for a in range(4): out.append(((('y',r,vec(a,1)),('y',s,vec(a,-1))),(),1))
        for m in range(lo,n):           # d(xi x): xi index j=n-m>=1 -> b.x_{j+1}
            j=n-m; out.append(((('y',j+1,TOP),('y',m,mu)),(),-n*inv(j+1)))
        for l in range(1,n):
            for (s1,s2,k) in BIL.get(mu,[]): out.append(((),(('e',l,s1),('e',n-l,s2)),c*(n-l)*k))
        return out
    def de(g):
        _,n,s1=g; out=[]
        for r in range(lo,n+1):
            l=n+1-r
            for (s,mu,k) in MB.get(s1,[]): out.append(((('y',r,mu),),(('e',l,s),),k))
            out.append(((('y',r,TOP),),(('e',l,s1),),-1))
        for l in range(1,n):
            out.append(((('y',n-l+1,TOP),),(('e',l,s1),),-l*inv(n-l+1)))
        return out
    return dy,de
def apply(mono,dy,de):
    ys,es=mono; out={}; seen=set()
    for i,g in enumerate(ys):
        if g in seen: continue
        seen.add(g); m=ys.count(g)
        for ny,ne,c in dy(g):
            r=canon(ys[:i]+ys[i+1:]+ny, ne+es)
            if r: out[r[0]]=(out.get(r[0],0)+m*c*r[1])%P
    for i,g in enumerate(es):
        for ny,ne,c in de(g):
            r=canon(ys+ny, es[:i]+ne+es[i+1:])
            if r: out[r[0]]=(out.get(r[0],0)+c*r[1])%P
    return {k:v for k,v in out.items() if v}
def raise_ops(k):
    ym,em=RM[k]
    return (lambda g:[((('y',g[1],w),),(),c) for w,c in ym.get(g[2],[])],
            lambda g:[((),(('e',g[1],s),),c) for s,c in em.get(g[2],[])])
def Fpoly(poly,dy,de,N2):
    """full F incl. phi^M with M = N' + f/2 (doubled N2=2N' of the state); phi set to 1"""
    out={}
    for (ys,es),v in poly.items():
        for k,c in apply((ys,es),dy,de).items(): out[k]=(out.get(k,0)+v*c)%P
        M2=N2+len(es); assert M2%2==0; M=M2//2
        if M:
            k=(tuple(sorted(ys+(('y',1,TOP),),key=KEY)),es); out[k]=(out.get(k,0)+v*M)%P
    return {k:v for k,v in out.items() if v}
def monos(D2,p0,wt):
    """b+f=p0; x_n (n>=2) depth 2n; S_l depth 2l+1"""
    g=[('y',n,w,2*n,w) for n in range(2,D2//2+1) for w in V]+[('e',l,s,2*l+1,neg(s)) for l in range(1,(D2-1)//2+1) for s in KETS]
    g.sort(key=lambda x:x[3])
    @lru_cache(None)
    def go(k,p,D):
        if p==0: return {(0,0,0,0):[((),())]} if D==0 else {}
        if k==len(g) or D<p*g[k][3]: return {}
        out={w:list(l) for w,l in go(k+1,p,D).items()}
        x=g[k]; nk=k if x[0]=='y' else k+1
        for w,l in go(nk,p-1,D-x[3]).items():
            w2=tuple(a+b for a,b in zip(w,x[4])); G=(x[0],x[1],x[2])
            out.setdefault(w2,[]).extend((((G,)+m[0],m[1]) if x[0]=='y' else (m[0],(G,)+m[1])) for m in l)
        return out
    return [canon(*m)[0] for m in go(0,p0,D2).get(wt,[])]
def build(basis,polys):
    rows={}
    for col,pl in enumerate(polys):
        for k,v in pl.items(): rows.setdefault(k,{})[col]=v
    return list(rows.values())
def ranks(R,X,nc):
    R=[r for r in R if r]; X=[r for r in X if r]; rows=R+X
    if not rows: return 0,0
    for part in (R,X): part.sort(key=lambda r:(-min(r),len(r)))
    rows=R+X; ln=[len(r) for r in rows]; ptr=np.concatenate([[0],np.cumsum(ln)]).astype(np.int64)
    idx=np.fromiter((c for r in rows for c in r),np.int32,ptr[-1]); val=np.fromiter((v%P for r in rows for v in r.values()),np.int64,ptr[-1])
    o=(ctypes.c_int*2)(); v=lambda a:a.ctypes.data_as(ctypes.c_void_p)
    L.rank2(len(rows),len(R),nc,v(ptr),v(idx),v(val),ctypes.c_int64(P),o); return o[0],o[1]
def block(a):
    lam,N2,D2,p0,c=a; t=time.time(); B=monos(D2,p0,lam)
    if not B: return a,0,0,0,0.
    R=[]
    for k in range(4): o=raise_ops(k); R+=build(B,[apply(m,*o) for m in B])
    p=(N2-lam[0])//2+1; dy,de=F_ops(c,p>1)
    if p==1: pl=[apply(m,dy,de) for m in B]
    else:
        pl=[{m:1} for m in B]
        for q in range(p): pl=[Fpoly(x,dy,de,N2-2*q) for x in pl]
    r1,r2=ranks(R,build(B,pl),len(B)); return a,len(B),len(B)-r1,len(B)-r2,time.time()-t

def jobs_for(mode, n, c):
    J = []
    if mode == "edge": cl = [(0, (0,0,0,0)), (1, (1,1,1,1)), (1, (1,1,1,-1))]
    else:
        cl = [(N, l+(l5,)) for N in range(0, 2*n-1) for l in itertools.product(range(N%2, N+1, 2), repeat=3)
              if l[0] >= l[1] >= l[2] for l5 in range(-l[2], l[2]+1, 2)]
    for N2, lam in cl:
        D2 = 2*n-2-N2
        if D2 > 0: J += [(lam, N2, D2, p0, c) for p0 in range(1, D2//3+1)]
    return cl, J

if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("mode", choices=["edge","all"]); a.add_argument("n1", type=int); a.add_argument("n2", type=int)
    a.add_argument("out"); a.add_argument("--c", type=int, default=777); a.add_argument("--procs", type=int, default=2); a = a.parse_args()
    T = time.time(); res = {}; J = []; ncl = {}
    for n in range(a.n1, a.n2+1):
        cl, j = jobs_for(a.mode, n, a.c); J += j; ncl[n] = len(cl); res[n] = {}
        if (2*n-2, (0,0,0,0)) in cl: res[n][(2*n-2, (0,0,0,0))] = 1        # phi^(n-1)
    J.sort(key=lambda j: -(j[2]*10 - abs(j[3]*5 - j[2])))
    with Pool(a.procs) as pool:
        for (lam, N2, D2, p0, _), nb, z, k, t in pool.imap_unordered(block, J, chunksize=1 if a.mode=="edge" else 16):
            n = (D2+N2)//2+1
            if k: res[n][(N2, lam)] = res[n].get((N2, lam), 0)+k
    json.dump({"mode": a.mode, "prime": P, "c": a.c, "classes_tested": ncl,
               "H": {n: [[N, list(l), v] for (N, l), v in sorted(r.items())] for n, r in res.items()}}, open(a.out, "w"))
    print(f"{a.mode} n={a.n1}..{a.n2} prime {P} c={a.c}: classes tested {ncl}  [{time.time()-T:.0f}s] -> {a.out}")
