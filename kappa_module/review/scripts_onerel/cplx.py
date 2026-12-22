"""referee (b): acyclicity.
 mode B r emax ntry deg seed : Theorem B'': complex Pi C[t_1..t_r] x Lambda(v_1..v_r), random non-negative exponents; ALL homology degrees, polynomial degree <= deg
 mode P r deg              : the same for every twist that occurs in the proof with N=r+1
 mode C N deg              : K(C) for N slots and every J, realised as forms on the hyperplanes; checks d K_k in K_(k-1), dim C, H_k for all k"""
import sys,itertools,random,time
from sp import *
def mons(n,d):
    if n==1: yield (d,); return
    if n==0:
        if d==0: yield ()
        return
    for i in range(d+1):
        for m in mons(n-1,d-i): yield (i,)+m
def pm(a,b):
    o=defaultdict(int)
    for k,x in a.items():
        for l,y in b.items(): o[tuple(i+j for i,j in zip(k,l))]+=x*y
    return {k:v for k,v in o.items() if v}
def ad(a,b,c=1):
    for k,v in b.items(): a[k]=a.get(k,0)+c*v
def perm(p): return (-1)**sum(p[j]>p[i] for i in range(len(p)) for j in range(i))
@lru_cache(None)
def minor(r,A,I):      # det (t_a^{i+1})_{a in A, i in I}
    o={}
    for p in itertools.permutations(range(len(I))):
        e=[0]*r
        for x,a in enumerate(A): e[a]+=I[p[x]]+1
        ad(o,{tuple(e):perm(p)})
    return o
def contract(F,r,I):   # iota_{v_I} F dt_1..dt_r : dict A(complement of remaining dt) -> poly ; sign: dt_A dt_{A^c} = sgn dt
    o={}
    for A in itertools.combinations(range(r),len(I)):
        rest=[a for a in range(r) if a not in A]; o[A]=pm({k:v*perm(list(A)+rest) for k,v in F.items()},minor(r,A,I))
    return o
def ext(om,r):         # exterior derivative; form = sum_A f_A dt_{A^c}
    o={}
    for A,f in om.items():
        rest=[a for a in range(r) if a not in A]
        for b in A:
            s=(-1)**sum(x<b for x in rest); B=tuple(a for a in A if a!=b); g=o.setdefault(B,{})
            for k,v in f.items():
                if k[b]: l=list(k); l[b]-=1; l=tuple(l); g[l]=g.get(l,0)+s*k[b]*v
    return o
flat=lambda om,tag=0:{(tag,A,k):v%P for A,f in om.items() for k,v in f.items() if v%P}
def fact(r):
    o=[1]
    for i in range(1,r+1):
        n=[0]*(len(o)+i-1)
        for a,x in enumerate(o):
            for b in range(i): n[a+b]+=x
        o=n
    return o
def homB(r,Pi,deg):    # returns list over degree of [H_0,...,H_r]
    res=[]
    for d in range(deg+1):
        dim=[0]*(r+2); rk=[0]*(r+2)
        for k in range(r+1):
            V=[]; W=[]
            for I in itertools.combinations(range(1,r+1),k):
                if sum(I)>d: continue
                for m in mons(r,d-sum(I)):
                    om=contract(pm(Pi,{m:1}),r,I); V.append(flat(om)); W.append(flat(ext(om,r)) if k else {})
            dim[k]=rank(V) if V else 0; assert dim[k]==len(V),'v_I not independent'
            rk[k]=rank(W) if any(W) else 0
        res.append([dim[k]-rk[k]-rk[k+1] for k in range(r+1)])
    return res
def mkPi(r,e,ee):
    Pi={(0,)*r:1}
    for l in range(r): Pi=pm(Pi,{tuple(e[l]*(i==l) for i in range(r)):1})
    for (a,b),x in ee.items():
        for _ in range(x): Pi=pm(Pi,{tuple(int(i==b) for i in range(r)):1,tuple(int(i==a) for i in range(r)):-1})
    return Pi
def checkB(r,e,ee,deg):
    h=homB(r,mkPi(r,e,ee),deg); f=fact(r)+[0]*(deg+1); return all(x[0]==f[d] and not any(x[1:]) for d,x in enumerate(h)),h
if __name__=="__main__":
    t0=time.time(); mode=sys.argv[1]
    if mode=='B':
        r,emax,ntry,deg,seed=map(int,sys.argv[2:7]); random.seed(seed); bad=0
        for _ in range(ntry):
            e=[random.randint(0,emax) for _ in range(r)]; ee={q:random.randint(0,emax) for q in itertools.combinations(range(r),2)}
            ok,h=checkB(r,e,ee,deg); bad+=not ok
            if not ok: print(e,ee,h)
        print(f"B'' r={r}: {ntry} random twists with exponents <= {emax}, polynomial degree <= {deg}, all homology degrees: wrong {bad}  {time.time()-t0:.0f}s")
        e=[0]*r; Pi=mkPi(r,e,{})
        if r>=2:   # control: twist with a field not tangent: factor (t_1+t_2)
            Q={tuple(int(i==0) for i in range(r)):1,tuple(int(i==1) for i in range(r)):1}
            # Pi C[t] is then not mapped to itself: d of iota_v leaves the space
            bad=0
            for d in range(1,4):
                V=[flat(contract(pm(Q,{m:1}),r,())) for m in mons(r,d)]; W=[flat(ext(contract(pm(Q,{m:1}),r,(j,)),r)) for j in range(1,d+1) for m in mons(r,d-j)]
                bad+=rank(V+W)!=rank(V)
            print("  control, factor t_1+t_2: Pi C[t] not stable in",bad,"of 3 degrees")
    elif mode=='P':
        r,deg=map(int,sys.argv[2:4]); seen=set(); bad=0
        for i in range(r+1):
            for J in itertools.product((0,1),repeat=r):
                for ep in ((0,1) if i else (1,)):
                    e=list(J)
                    if i: e[i-1]+=1+ep
                    if (tuple(e),i) in seen: continue
                    seen.add((tuple(e),i)); ok,h=checkB(r,e,{(a,i-1):1 for a in range(i-1)} if i else {},deg); bad+=not ok
        print(f"B'' r={r}: all {len(seen)} twists of the proof, degree <= {deg}, all homology degrees: wrong {bad}  {time.time()-t0:.0f}s")
    else:
        N,deg=map(int,sys.argv[2:4]); r=N-1
        for nj in range(N+1):
            J=tuple(range(N-nj,N))            # Y slots last ; the complex depends only on |J| up to relabelling
            HY=[('d',m,l) for m in range(N) for l in range(m)]+[('0',m,m) for m in J]
            def restrict(m0,mon,H):            # h_{m0}=mon ; returns poly in N-1 variables
                typ,m,l=H
                if typ=='d':
                    if m0 not in (m,l): return {}
                    e=list(mon); e[l]+=e[m]; del e[m]; return {tuple(e):1 if m0==m else -1}
                if m0!=m: return {}
                e=list(mon); e[m]-=1
                if e[m]: return {}
                del e[m]; return {tuple(e):1}
            out=[]; sub=0; dimbad=0
            for d in range(1,deg+1):          # d = degree of h
                dim=[0]*(r+2); rk=[0]*(r+2); prev=None
                for k in range(r+1):
                    V=[]; W=[]
                    for I in itertools.combinations(range(1,N),k):
                        dd=d-sum(I)
                        for m0 in range(N):
                            base=[int(l in J and l!=m0)+int(l==m0) for l in range(N)]; x=dd-sum(base)
                            if x<0: continue
                            for mo in mons(N,x):
                                mon=tuple(a+c for a,c in zip(base,mo)); v={}; w={}
                                for h,H in enumerate(HY):
                                    F=restrict(m0,mon,H)
                                    if not F: continue
                                    om=contract(F,r,I); v.update(flat(om,h))
                                    if k: w.update(flat(ext(om,r),h))
                                if v: V.append(v); W.append(w)
                    dim[k]=rank(V) if V else 0; rk[k]=rank(W) if any(W) else 0
                    if k and prev is not None and any(W): sub+=rank(prev+W)!=dim[k-1]
                    prev=V
                import math
                R=lambda x:math.comb(x+N-1,N-1) if x>=0 else 0
                dC=sum(R(d-1-sum(1 for l in J if l!=m)) for m in range(N))-sum(R(d-nj-j-1) for j in range(N)); dimbad+=dC!=dim[0]
                ec=0
                for S in range(r+1):
                    pass
                out.append([dim[k]-rk[k]-rk[k+1] for k in range(r+1)])
            # predicted H0 = ch C prod(1-q^j)
            def chC(d): return sum(R(d-1-sum(1 for l in J if l!=m)) for m in range(N))-sum(R(d-nj-j-1) for j in range(N)) if d>0 else 0
            pr=[]
            for d in range(1,deg+1):
                s=0
                for k in range(r+1):
                    for I in itertools.combinations(range(1,N),k): s+=(-1)**k*chC(d-sum(I))
                pr.append(s)
            ok=[x[0] for x in out]==pr and not any(any(x[1:]) for x in out) and not sub and not dimbad
            print(f"K(C) N={N}, |J|={nj}, degree of h <= {deg}: H_0 {[x[0] for x in out]} predicted {pr}; higher homology {[x[1:] for x in out if any(x[1:])]}; d leaves the complex {sub}; dim C wrong {dimbad} {'OK' if ok else 'DIFFERENT'} {time.time()-t0:.0f}s",flush=True)
