"""Referee's own model of the module: the slice algebra M with the lowering operators f_b of Lemma 2.4 (eqs. fb1, fb2), written from the text.
Clifford algebra: Fock space of 4 fermions; S in the even half (8_s).  Exact arithmetic mod P.  Imports nothing from the repository.
Multiplicity of (N;lam) in H_{n,nu} = dim{ so(8)-h.w. vectors of weight lam, no x_1, p=nu-N variables, killed by f^{N-l2+1} }."""
import itertools, random, sys
from functools import lru_cache
P=(1<<31)-1
inv=lambda a:pow(a%P,P-2,P); half=inv(2)
STATES=list(itertools.product((0,1),repeat=4)); EVEN=[s for s in STATES if sum(s)%2==0]; ODD=[s for s in STATES if sum(s)%2]
def ladder(j,dag,s):
    if s[j]==dag: return None
    t=list(s); t[j]=dag; return (-1)**sum(s[:j]), tuple(t)
# vector components v[(j,+1)], v[(j,-1)], norm v.v = 2 sum_j v[(j,1)] v[(j,-1)];  slash v = sum_j 2 v[(j,1)] a_j^+ + v[(j,-1)] a_j
VI=[(j,s) for j in range(4) for s in (1,-1)]
def slash_on(vi,s):                 # coefficient matrix of the component vi of v: state s -> (coef,state)
    r=ladder(vi[0],1 if vi[1]==1 else 0,s)
    return None if r is None else ((2 if vi[1]==1 else 1)*r[0],r[1])
# invariant symmetric pairing on spinors: <slash v a, b> = eps <a, slash v b>; solve by propagation (eps=+1)
def pairing():
    comp=lambda s:tuple(1-x for x in s); B={(0,0,0,0):1}
    # B[s] = <s, comp s>;  use both halves
    ch=True
    while ch:
        ch=False
        for vi in VI:
            for s in STATES:
                r=slash_on(vi,s)
                if r is None: continue
                c,t=r                     # slash|s>=c|t> ; <t,comp t>*c = <s, slash comp t>
                r2=slash_on(vi,comp(t)); assert r2 and r2[1]==comp(s)
                if s in B and t not in B: B[t]=B[s]*r2[0]*inv(c)%P; ch=True
                elif s in B and t in B: assert (B[t]*c-B[s]*r2[0])%P==0
    return B
PB=pairing(); comp=lambda s:tuple(1-x for x in s)
# weights (doubled) of the coordinate functions.  A spinor state s has weight (2s-1)/..., slash v invariant: v[(j,1)] multiplies a_j^+ (raises s_j)
def wS(s): return tuple(1-2*x for x in s)        # coordinate function S^s has the opposite weight of the state s
def wV(vi): return tuple((-2*vi[1] if i==vi[0] else 0) for i in range(4))
# generators: ('x',n,vi), ('S',n,s)
def polyadd(a,b,c=1):
    for k,v in b.items():
        a[k]=(a.get(k,0)+c*v)%P
        if not a[k]: del a[k]
    return a
def norm(xs,ss):
    ss=list(ss); sg=1
    for i in range(1,len(ss)):
        j=i
        while j and ss[j-1]>ss[j]: ss[j-1],ss[j]=ss[j],ss[j-1]; sg=-sg; j-=1
    if any(ss[i]==ss[i+1] for i in range(len(ss)-1)): return None
    return sg,(tuple(sorted(xs)),tuple(ss))
def bdot(bi,n): return ('x',n,(bi[0],-bi[1]))     # b = unit vector with b[bi]=1: b.x = x[(j,-sigma)]
CC=[1]                                            # c' of eq. (fb2)
@lru_cache(None)
def f_gen(bi,g,cc):
    """image of a generator under f_b (phi=1): list of (coef, xs, ss)"""
    n=g[1]; out=[]; bx=lambda m: bdot(bi,m)
    # xi = - sum_{k>=2} (b.x_k) t^{k-1}/k
    if g[0]=='x':
        vi=g[2]
        if vi==bi:                                # b (x.x)/(2t): [t^{n+1}] x.x /2 = sum_{r+s=n+1} sum_j x_r[j+] x_s[j-]
            for r in range(1,n+1):
                for j in range(4): out.append((1,(('x',r,(j,1)),('x',n+1-r,(j,-1))),()))
        for k in range(2,n+1):                    # d(xi x): n * sum xi_{k-1} x_{n-k+1}
            out.append((-n*inv(k)%P,(bx(k),('x',n-k+1,vi)),()))
        # c' <S, slash b gamma^vi dS>: component along vi of the vector gamma: gamma^i v_i = slash v, so gamma^{vi} = matrix of v[(j,-sigma)] up to the metric
        wi=(vi[0],-vi[1])                         # v.w = sum v[(j,1)]w[(j,-1)]+v[(j,-1)]w[(j,1)], slash v = sum_i v^i gamma_i => gamma^{(j,s)} = coefficient matrix of v[(j,-s)]
        for s in EVEN:
            r=slash_on(wi,s)
            if r is None: continue
            r2=slash_on(bi,r[1])
            if r2 is None: continue
            c=r[0]*r2[0]*PB[comp(r2[1])]          # <S, state r2[1]> = S^{comp} <comp, r2>
            for m in range(1,n):                  # S_{n-m} m S_m
                out.append((cc*c*m%P,(),(('S',n-m,comp(r2[1])),('S',m,s))))
    else:
        t=g[2]
        # -(slash x slash b S)/(2 t) : [t^{n+1}] ;  component t
        for s in EVEN:
            r=slash_on(bi,s)
            if r is None: continue
            for vi in VI:
                r2=slash_on(vi,r[1])
                if r2 is None or r2[1]!=t: continue
                for m in range(1,n+1): out.append((-half*r[0]*r2[0]%P,(('x',n+1-m,vi),),(('S',m,s),)))
        for k in range(2,n+1): out.append((-(n-k+1)*inv(k)%P,(bx(k),),(('S',n-k+1,t),)))
    return tuple(out)
def f_b(bi,poly,N2):
    """poly: {(xs,ss):c} homogeneous of rotation weight N2/2 with phi=1; phi-power M=N+#S/2; f phi = b.x_1"""
    o={}
    for (xs,ss),c in poly.items():
        M2=N2+len(ss); assert M2%2==0
        if M2: polyadd(o,{(tuple(sorted(xs+(bdot(bi,1),))),ss):1},c*(M2//2))
        for i,g in enumerate(xs):
            for a,x2,s2 in f_gen(bi,g,CC[0]):
                r=norm(xs[:i]+xs[i+1:]+x2,s2+ss)
                if r: polyadd(o,{r[1]:r[0]},c*a)
        for i,g in enumerate(ss):
            for a,x2,s2 in f_gen(bi,g,CC[0]):
                r=norm(xs+x2,ss[:i]+s2+ss[i+1:])
                if r: polyadd(o,{r[1]:r[0]},c*a)
    return o
def rot_gen(u,v,g):                               # so(8) rotation  x -> u (v.x) - v (u.x),  S -> (1/4)[slash u, slash v] S ; u,v component labels
    out=[]
    if g[0]=='x':
        vi=g[2]
        if vi==u: out.append((1,(bdot(v,g[1]),),()))
        if vi==v: out.append((-1,(bdot(u,g[1]),),()))
    else:
        for a,b,sg in ((u,v,1),(v,u,-1)):
            for s in EVEN:
                r=slash_on(b,s)
                if r is None: continue
                r2=slash_on(a,r[1])
                if r2 is None or r2[1]!=g[2]: continue
                out.append((sg*half*half*r[0]*r2[0]%P,(),(('S',g[1],s),)))
    return out
def rot(u,v,poly):
    o={}
    for (xs,ss),c in poly.items():
        for i,g in enumerate(xs):
            for a,x2,s2 in rot_gen(u,v,g): polyadd(o,{(tuple(sorted(xs[:i]+xs[i+1:]+x2)),ss):1},c*a)
        for i,g in enumerate(ss):
            for a,x2,s2 in rot_gen(u,v,g):
                r=norm(xs,ss[:i]+s2+ss[i+1:])
                if r: polyadd(o,{r[1]:r[0]},c*a)
    return o
def weight(m): 
    w=(0,0,0,0)
    for g in m[0]: w=tuple(a+b for a,b in zip(w,wV(g[2])))
    for g in m[1]: w=tuple(a+b for a,b in zip(w,wS(g[2])))
    return w
def rank_mod(rows):
    piv={}
    for r in rows:
        r=dict(r)
        while r:
            k=min(r)
            if k in piv:
                c=r[k]
                for q,x in piv[k].items():
                    y=(r.get(q,0)-c*x)%P
                    if y: r[q]=y
                    else: r.pop(q,None)
            else:
                iv=inv(r[k]); piv[k]={q:x*iv%P for q,x in r.items()}; break
    return len(piv),piv
def nullspace(rows,cols):
    """vectors c in F^cols with sum_j r[j] c[j]=0 for all rows"""
    r,piv=rank_mod(rows)
    # back substitution to reduced form
    for k in sorted(piv,reverse=True):
        row=piv[k]
        for q in [q for q in row if q!=k and q in piv]:
            c=row.get(q,0)
            if c:
                for a,x in piv[q].items():
                    y=(row.get(a,0)-c*x)%P
                    if y: row[a]=y
                    else: row.pop(a,None)
    free=[c for c in cols if c not in piv]; out=[]
    for f in free:
        v={f:1}
        for k,row in piv.items():
            if f in row: v[k]=(-row[f])%P
        out.append(v)
    return out
# simple raising operators of so(8) act on functions so that they raise wV,wS weights by e_a -+ e_b
def raising():
    ops=[]
    for a,b,sb in ((0,1,-1),(1,2,-1),(2,3,-1),(2,3,1)):
        want=[0]*4; want[a]=2; want[b]=2*sb
        for u in VI:
            for v in VI:
                if VI.index(u)<VI.index(v) and tuple(-x-y for x,y in zip(wV(u),wV(v)))==tuple(want): ops.append((u,v))
    return ops
RAISE=raising()
def monomials(D2,p,lam):
    gens=[(('x',n,vi),2*n,wV(vi)) for n in range(2,D2//2+1) for vi in VI]+[(('S',l,s),2*l+1,wS(s)) for l in range(1,D2//2+1) for s in EVEN]
    gens.sort(key=lambda g:g[1]); out=[]
    def go(j,p,D,w,xs,ss):
        if p==0:
            if D==0 and w==(0,0,0,0): out.append((tuple(sorted(xs)),tuple(sorted(ss))))
            return
        for i in range(j,len(gens)):
            g,d,wg=gens[i]
            if d*p>D: break
            if max(abs(x) for x in w)>2*p: return
            if g[0]=='x': go(i,p-1,D-d,tuple(a-b for a,b in zip(w,wg)),xs+(g,),ss)
            else: go(i+1,p-1,D-d,tuple(a-b for a,b in zip(w,wg)),xs,ss+(g,))
    go(0,p,D2,lam,(),()); return out
B1=[bi for bi in VI if wV((bi[0],-bi[1]))==(2,0,0,0)][0]
def mult(N2,lam,D2,p):
    """dim of h.w. vectors in H, and number of candidates"""
    if D2==0: return (1,1) if (p==0 and lam==(0,0,0,0)) else (0,0)
    M=monomials(D2,p,lam)
    if not M: return 0,0
    rows={}
    for m in M:
        for i,(u,v) in enumerate(RAISE):
            for k,c in rot(u,v,{m:1}).items(): rows.setdefault((i,k),{})[m]=c
    hw=nullspace(list(rows.values()),M)
    if not hw: return 0,0
    ims=[]
    for z in hw:
        n2=N2
        for _ in range((N2-lam[0])//2+1): z=f_b(B1,z,n2); n2-=2
        ims.append(z)
    return len(hw)-rank_mod(ims)[0],len(hw)
def selftest(seed=1,trials=40):
    rnd=random.Random(seed); bad=0
    for _ in range(trials):
        xs=[('x',rnd.randint(1,4),rnd.choice(VI)) for _ in range(rnd.randint(0,2))]; ss=[('S',rnd.randint(1,4),rnd.choice(EVEN)) for _ in range(rnd.randint(0,3))]
        r=norm(xs,ss)
        if not r: continue
        N2=len(ss)%2+2*rnd.randint(0,2)
        for a in range(8):
            b=rnd.choice(VI); a_=VI[a]; m={r[1]:1}
            l=f_b(a_,f_b(b,m,N2),N2-2); q=f_b(b,f_b(a_,m,N2),N2-2); polyadd(l,q,-1); bad+=bool(l)
    return bad
if __name__=='__main__':
    for c in (1,2,0,-1): CC[0]=c%P; f_gen.cache_clear(); print("c'=",c,"non-commuting pairs",selftest())
