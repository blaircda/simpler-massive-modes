"""PROOF_ONEREL.md sec. 4: the lower bound, tested directly.
W = path-ordered exponential, t=0 to s, of x^A nabla_A + sum_{A<B} d(psi_AB) D^AB (without psi_45), with x^4, psi_i5, psi_ij multiplied by u=1-s/t; terms with one g=1 letter.
Projection: D^i5 and D^ij standing on the left give 0, D^i4 standing on the right gives 0.  Functionals f on words in nabla_A, chi^A that vanish on T R T (R=sum [nabla_A,chi^A]) and on nabla_4 T.
Family I: f(W).  Family II: s x^4_1 h(W_0), h on g=0 words.   Checks at every order in s that is computed:
 (a) both families are invariant under the deformed transformation (onerel_reduced.act(...,deformed=True));  (b) leading coefficients per level = T1 of onerel_formula.py, and they are invariant under the undeformed one.
Control: the condition f(nabla_4 T)=0 dropped.    Arithmetic mod p.   Usage: onerel_holonomy.py w1..w5   (doubled weights, w4+w5=2)"""
import sys,time,itertools
from collections import defaultdict
from functools import lru_cache
import onerel_reduced as rm
from onerel_formula import T1,T0
P=rm.P; EPS5=rm.EPS5; t0=time.time(); w=tuple(map(int,sys.argv[1:6])); T=T1(w); LMAX=max(T); NU2=sum(w)
par=lambda u:sum(1 for a in u if a>4)&1; gl=lambda a:1 if a in (3,4,5,6,7) else 0            # letters 0..4 nabla_A, 5..9 chi^A
def Dact(d,a):
    A,B=d
    if a<5: return [(-1,(5+B,))] if a==A else [(1,(5+A,))] if a==B else []
    return [(2*e,(p[3],p[4])) for p,e in EPS5.items() if p[:3]==(A,B,a-5)]
def DD(d,b): return [(-2*e,(p[4],)) for p,e in EPS5.items() if p[:4]==d+b]
right=lambda d:d[1]==3 and d[0]<3
@lru_cache(maxsize=None)
def R(u,I,y):
    o=defaultdict(int)
    if y[0]=='D' and right(y[1]):
        if y[1] in I: return ()
        k=sum(1 for a in I if a>y[1]); return (((u,tuple(sorted(I+(y[1],)))),(-1)**k),)
    if not I:
        if y[0]=='l': return (((u+(y[1],),()),1),)
        sg=1
        for t,a in enumerate(u):
            for c,l in Dact(y[1],a): o[(u[:t]+l+u[t+1:],())]-=(-1)**par(u)*sg*c
            if a>4: sg=-sg
        return tuple((k,v) for k,v in o.items() if v)
    d=I[-1]; J=I[:-1]; odd=y[0]=='D' or y[1]>4
    for (v,K),c in R(u,J,y):
        for st,c2 in R(v,K,('D',d)): o[st]+=(-1 if odd else 1)*c*c2
    for c,l in (Dact(d,y[1]) if y[0]=='l' else DD(d,y[1])):
        cur={(u,J):c}
        for a in l:
            nx=defaultdict(int)
            for (v,K),cc in cur.items():
                for st,c2 in R(v,K,('l',a)): nx[st]+=cc*c2
            cur=nx
        for st,cc in cur.items(): o[st]+=cc
    return tuple((k,v) for k,v in o.items() if v)
A=[]
for n in range(1,LMAX+1):
    for a in range(5):
        A.append((n,0,('x',a,n),('l',a),1,2))
        if a==3: A.append((n-1,1,('x',a,n),('l',a),-1,2))
    for (a,b) in rm.PAIRS:
        A.append((n,0,('p',a,b,n),('D',(a,b)),n,1))
        if rm.upow(('p',a,b)) and n>1: A.append((n-1,1,('p',a,b,n),('D',(a,b)),-(n-1),1))
W=[[defaultdict(int) for _ in range(LMAX+1)] for g in (0,1)]; W[0][0][(0,(),(),((),()))]=1
nu=lambda e,o:2*len(e)+len(o)
def step(g0,src,p,items,ip):
    for m,sp,f,y,c,v in items:
        q=p-m
        if q<0: continue
        for (s1,e,o,(u,I)),k in list(W[g0][q].items()):
            if nu(e,o)+v>NU2 or p+s1+sp>LMAX: continue
            if f[0]=='p':
                if f in o: continue
                sg=(-1)**(par(u)+len(I)+sum(1 for z in o if z>f)); e2,o2=e,tuple(sorted(o+(f,)))
            else: sg=1; e2,o2=tuple(sorted(e+(f,))),o
            for st,c2 in R(u,I,y): key=(s1+sp,e2,o2,st); src[key]=(src[key]+k*c*c2*sg*ip)%P
A0=[a for a in A if not rm.isg(a[2])]; A1=[a for a in A if rm.isg(a[2])]
for p in range(1,LMAX+1):
    ip=pow(p,P-2,P); step(0,W[0][p],p,A0,ip); step(1,W[1][p],p,A0,ip); step(0,W[1][p],p,A1,ip)
wtm=lambda e,o:tuple(map(sum,zip(*[rm.wt(f) for f in e+o]))) if e+o else (0,)*5
Phi=defaultdict(lambda:defaultdict(int)); Ph0=defaultdict(lambda:defaultdict(int)); w0=tuple(a-2*(i==3) for i,a in enumerate(w))
for p in range(LMAX+1):
    for (sp,e,o,(u,I)),k in W[1][p].items():
        if not I and k and nu(e,o)==NU2 and wtm(e,o)==w: Phi[u][(p+sp,(e,o))]+=k
    for (sp,e,o,(u,I)),k in W[0][p].items():
        if not I and k and nu(e,o)==NU2-2 and wtm(e,o)==w0 and p+sp+1<=LMAX: Ph0[u][(p+sp+1,(tuple(sorted(e+(('x',3,1),))),o))]+=k
# all g=1 words of weight w, and the relations u R v
lw=lambda a:tuple(2*int(i==a) for i in range(5)) if a<5 else tuple(1-2*int(i==a-5) for i in range(5))
def words(v,g):
    out=[]
    def rec(cur,left,g):
        if not any(left) and g==0: out.append(cur)
        for a in range(10):
            l=tuple(x-y for x,y in zip(left,lw(a)))
            if sum(l)<0 or gl(a)>g: continue
            rec(cur+(a,),l,g-gl(a))
    rec((),v,g); return out
WD=words(w,1); idx={u:i for i,u in enumerate(WD)}; assert set(Phi)<=set(idx)
rel=[]
wr=tuple(a-1 for a in w)
for uv in (words(wr,0) if sum(wr)>=0 else []):
    for t in range(len(uv)+1):
        r=defaultdict(int)
        for a in range(5): r[idx[uv[:t]+(a,5+a)+uv[t:]]]+=1; r[idx[uv[:t]+(5+a,a)+uv[t:]]]-=1
        rel.append(r)
def functionals(rows):          # nullspace: f with f(row)=0
    piv={}
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        for k in sorted(r):
            if k in piv and k in r:
                c=r[k]
                for a,b in piv[k].items():
                    v=(r.get(a,0)-c*b)%P
                    if v: r[a]=v
                    else: r.pop(a,None)
        # full reduction
        ch=True
        while ch:
            ch=False
            for k in list(r):
                if k in piv:
                    c=r[k]
                    for a,b in piv[k].items():
                        v=(r.get(a,0)-c*b)%P
                        if v: r[a]=v
                        else: r.pop(a,None)
                    ch=True; break
        if not r: continue
        k=min(r); iv=pow(r[k],P-2,P); r={a:b*iv%P for a,b in r.items()}
        for kk,q in piv.items():
            if k in q:
                c=q[k]
                for a,b in r.items():
                    v=(q.get(a,0)-c*b)%P
                    if v: q[a]=v
                    else: q.pop(a,None)
        piv[k]=r
    free=[i for i in range(len(WD)) if i not in piv]
    return [dict([(j,1)]+[(k,-q[j]%P) for k,q in piv.items() if j in q]) for j in free]
def series(f):
    r=defaultdict(int)
    for i,c in f.items():
        for k,v in Phi.get(WD[i],{}).items(): r[k]=(r[k]+c*v)%P
    return {k:v for k,v in r.items() if v}
def noninv(S,deformed):          # S: {(k,mono):c}; number of (kappa mode) with non-zero variation, orders <= LMAX
    bad=0
    for D in rm.PARS:
        for j in range(LMAX):
            o=defaultdict(int)
            for (k,m),v in S.items():
                for (s,key),z in rm.act(m,D,j,deformed).items():
                    if k+s<=LMAX: o[(k+s,key)]=(o[(k+s,key)]+v*z)%P
            bad+=any(o.values())
    return bad
def leading(rows):
    piv={}
    for r in rows:
        r=dict(r)
        while r:
            k=min(r)
            if k in piv:
                c=r[k]
                for a,b in piv[k].items():
                    v=(r.get(a,0)-c*b)%P
                    if v: r[a]=v
                    else: r.pop(a,None)
            else: iv=pow(r[k],P-2,P); piv[k]={a:b*iv%P for a,b in r.items()}; break
    lev=defaultdict(int)
    for k in piv: lev[k[0]]+=1
    return dict(sorted(lev.items())),[{(l,m):v for (l,m),v in q.items() if l==k[0]} for k,q in piv.items()]
start=[{idx[u]:1} for u in WD if u[0]==3]
F1=functionals(rel+start); I1=[series(f) for f in F1]; I2=[{k:v%P for k,v in r.items() if v%P} for r in Ph0.values()]; tm=time.time()
lev,L=leading(I1+I2)
print("weight",tuple(a/2 for a in w),f"family I {len(I1)}, II {len(I2)} (h-words {len(words(w0,0)) if min(sum(w0),1)>=0 else 0}); algebra {sum(T.values())}; leading terms per level {lev}, count {T}, equal {lev==T}")
sub=I1+I2; 
print("  deformed invariance violated by",sum(noninv(S,True)>0 for S in sub),"of",len(sub),"series; undeformed invariance violated by",sum(noninv(S,False)>0 for S in L),"of",len(L),"leading terms",f"{time.time()-t0:.0f}s",flush=True)
F0=functionals(rel); C=[series(f) for f in F0]; print("  control (no condition on nabla_4 T):",sum(noninv(S,True)>0 for S in C),"of",len(C),"series not invariant",f"{time.time()-t0:.0f}s")
