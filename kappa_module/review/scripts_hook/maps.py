"""Props. 1 and 2 of PROOF_HOOK.md as statements about maps.  Own code from the definitions (gamma matrices, arc ring, all 16 components of kappa).
Coordinates: ('x',i,s,n) weight s*e_i, constraint C=sum_i X[+i]X[-i]; ('t',S,n) S in {+-}^5 with an odd number of minuses, weight S/2.
 Q theta = xslash kappa, Q x^m = beta(Q theta, Gamma^m d theta).
 For a weight (w1,w2,w3,m,m), nu=w1+w2+w3 and each level:
  P1a dim of the kernel of all kappa modes in B=P/I;  P1b rank of res on it;  P1c res image inside A^kappa (reduced model = same Q with l<0 coordinates dropped);  P1d dim A^kappa ; words
  P2a lowest psi-degree part killed by delta_-;  P2b invariant under diffeos;  P2c is a polynomial in x, Y;  P2d dims of gr per number b of Y's against the formula per b
usage maps.py w1 w2 w3 m mode(1: both, 2: only reduced) maxsec    doubled weights"""
import sys,itertools,time
from collections import defaultdict
from la import nullspace,rank,P
w=tuple(map(int,sys.argv[1:5])); w=w+(w[3],); MODE=int(sys.argv[5]); TB=float(sys.argv[6]); t0=time.time(); NU2=w[0]+w[1]+w[2]
def gam(i,s,ket):                      # Gamma_{s i}: raises (s=+1)/lowers slot i
    if ket[i]==s: return None
    sg=1
    for b in range(i):
        if ket[b]==1: sg=-sg
    k=list(ket); k[i]=s; return tuple(k),sg
neg=lambda s:tuple(-x for x in s)
KET=list(itertools.product((1,-1),repeat=5))
def beta(eta):                          # beta(|s>,|-s>)=b[s], beta(G a,b)=eta beta(a,G b)
    b={KET[0]:1}; todo=[KET[0]]
    while todo:
        s=todo.pop()
        for i in range(5):
            # a=|s'> with G_v a ~ |s>:  beta(G_v s', -s)= eta beta(s',G_v(-s))
            sp=list(s); sp[i]=-s[i]; sp=tuple(sp); g=gam(i,s[i],sp); h=gam(i,s[i],neg(s))   # G_v lifts s'->s ; on -s: slot i is -s[i] -> s[i] = -sp
            assert g and h and h[0]==neg(sp)
            v=eta*b[s]*g[1]*h[1]
            if sp in b: assert b[sp]==v
            else: b[sp]=v; todo.append(sp)
    return b
for eta in (1,-1):
    try: b_=beta(eta)
    except AssertionError: continue
    # symmetric?  beta(a,G_v b) on odd-chirality kets
    sym=set()
    for s in KET:
        for i in range(5):
            for e in (1,-1):
                g=gam(i,e,s)
                if g:
                    a=neg(g[0]); x=b_[a]*g[1]; g2=gam(i,e,a); y=b_[s]*g2[1]; assert g2[0]==neg(s); sym.add(x*y)
    if sym=={1}: BET=b_; break
else: raise SystemExit("no symmetric form")
TH=[s for s in KET if s.count(-1)%2==1]            # coordinate theta[S], ket |-S>
KA=[s for s in KET if s.count(-1)%2==0]            # kappa[S], ket |-S>
# xslash = sum X[+i] G_{-i} + X[-i] G_{+i};  delta theta[S] = coefficient of |-S>
DT=defaultdict(list)                               # (sigma,S)-> (i,s,c): theta[S] -> c X[s i]
for sg in KA:
    for i in range(5):
        for s in (1,-1):
            g=gam(i,-s,neg(sg))
            if g: DT[(sg,neg(g[0]))].append((i,s,g[1]))
VEC={}                                             # X[s i] <- list (S1,S2,c): c (Qtheta)[S1] d theta[S2]
for i in range(5):
    for s in (1,-1):
        L=[]
        for S2 in TH:
            g=gam(i,s,neg(S2))
            if g: L.append((neg(neg(g[0])),S2,BET[neg(g[0])]*g[1]))    # partner ket = -g0 = |-S1> -> S1=g0
        VEC[(i,s)]=[(S1,S2,c) for S1,S2,c in L]
def ell(g):                                        # (sum3 - nu, w4-w5) as lexicographic l, a>b>0 : value a=1000,b=1 not generic enough -> use a=10,b=3
    if g[0]=='x': W=[0]*5; W[g[1]]=2*g[2]; nu=2
    else: W=list(g[1]); nu=1
    return 10*(W[0]+W[1]+W[2]-nu)+3*(W[3]-W[4])
def Qg(g,sg,j):                                    # odd derivation with kappa[sg] t^j ; list (coef, evens, odds) ; even factors commute
    o=[]
    if g[0]=='t':
        n=g[2]-j
        if n>=1:
            for i,s,c in DT.get((sg,g[1]),()): o.append((c,(('x',i,s,n),),()))
    else:
        for S1,S2,c in VEC[(g[1],g[2])]:
            for i,s,c1 in DT.get((sg,S1),()):
                for m in range(1,g[3]-j): o.append((c*c1*m,(('x',i,s,g[3]-j-m),),(('t',S2,m),)))
    return o
def act(mono,sg,j,keep=lambda g:True,part=None):
    ev,od=mono; out=defaultdict(int)
    if part!='minus':
        for a in range(len(ev)):
            for c,e2,o2 in Qg(ev[a],sg,j):
                if not all(keep(z) for z in e2+o2) or o2[0] in od: continue
                pos=sum(1 for y in od if y<o2[0]); out[(tuple(sorted(ev[:a]+ev[a+1:]+e2)),tuple(sorted(od+o2)))]+=c*(-1)**pos
    if part!='plus':
        for a in range(len(od)):
            for c,e2,o2 in Qg(od[a],sg,j):
                if not all(keep(z) for z in e2): continue
                out[(tuple(sorted(ev+e2)),od[:a]+od[a+1:])]+=c*(-1)**a
    return out
GENX=[('x',i,s) for i in range(5) for s in (1,-1)]; GENT=[('t',S) for S in TH]
def wt(g):
    if g[0]=='x': W=[0]*5; W[g[1]]=2*g[2]; return tuple(W)
    return g[1]
from functools import lru_cache
def monomials(wgt,nu2,lev,types):
    """all monomials of weight wgt, nu2, level lev in the generator types"""
    types=list(types); W=[wt(t) for t in types]; out=[]
    def rec(i,wg,nu,ev,od):
        if i==len(types):
            if nu==0 and not any(wg): out.append((ev,od))
            return
        t=types[i]; cost=2 if t[0]=='x' else 1; k=0
        while k*cost<=nu:
            rec(i+1,tuple(a-k*b for a,b in zip(wg,W[i])),nu-k*cost,ev+((t,k),) if t[0]=='x' and k else ev,od+((t,k),) if t[0]=='t' and k else od); k+=1
    # prune by weight bound: |remaining weight| sums
    rec(0,wgt,nu2,(),())
    res=[]
    for ev,od in out:
        L=list(ev)+list(od); tot=sum(k for _,k in L)
        if tot>lev: continue
        def modes(i,lv,e,o):
            if i==len(L):
                if lv==0: res.append((tuple(sorted(e)),tuple(sorted(o))))
                return
            t,k=L[i]
            def ch(k,mn,lv,cur):
                if k==0: modes(i+1,lv,e+cur if t[0]=='x' else e,o+cur if t[0]=='t' else o); return
                for n in range(mn,lv+1): ch(k-1,n if t[0]=='x' else n+1,lv-n,cur+(t+(n,),))
            ch(k,1,lv,())
        modes(0,lev,(),())
    return res
_types={}
def content(wgt,nu2,allt):                        # cache of contents would be large; simple recursion used
    pass
REDT=[g for g in GENX+GENT if ell(g+(1,) if g[0]=='x' else g+(1,))==0]
assert len(REDT)==9 and sum(1 for g in GENX+GENT if ell(g+(1,))>0)==2
isred=lambda g: g[:-1] in set(REDT)
REDS=set(REDT); isred=lambda g:g[:-1] in REDS
SIG0=[s for s in KA if s[0]+s[1]+s[2]==-1 and s[3]==s[4]] ; 
# kappa components preserving l: those acting inside the reduced model
SIG0=[sg for sg in KA if any((sg,g[1]) in DT and any(('x',i,s) in REDS for i,s,c in DT[(sg,g[1])]) for g in REDT if g[0]=='t')]
assert len(SIG0)==6,len(SIG0)
def tensor(rowsf,basis):                           # build rows: equations indexed by output monomials
    eq=defaultdict(dict)
    for m in basis:
        for tag,out in rowsf(m):
            for k,v in out.items():
                if v%P: eq[(tag,k)][m]=v%P
    return list(eq.values())
def torus(w,s):                                    # words per level and per b
    def fac(n):
        o=[1]
        for i in range(1,n+1):
            q=[0]*(len(o)+i-1)
            for x,c in enumerate(o):
                for y in range(i): q[x+y]+=c
            o=q
        return o
    out=defaultdict(int)
    for b in range(abs(s),min(w)+1,2):
        if (w[0]-b)%2: continue
        n=[(x-b)//2 for x in w]; b4,b5=(b+s)//2,(b-s)//2; ns=n+[b4,b5]; t=fac(sum(ns))
        for k in ns:
            for i in range(1,k+1):
                q=t[:]; o=[0]*(len(t)-i+1)
                for z in range(len(o)-1,-1,-1):
                    o[z]=q[z+i-1]
                    for y in range(i): q[z+y]-=o[z]
                t=o
        for i,c in enumerate(t):
            if c: out[(b,i+sum(n)+2*b+b4*(b4-1)//2+b5*(b5-1)//2)]+=c
    return out
F=torus(w[:3],w[3]); levs=[l for _,l in F]
def Yexp(B,n):                                     # Y_{B,n}=sum_i sum_m x^i_m psi_{iB,n-m}: list of (sign, x, theta); signs fixed by delta_- Y = 0
    return YC[B](n)
# fix signs of psi_i so that sum_i c_i x^i psi_i is invariant under delta_-
def ysign(B):
    th=[g for g in REDT if g[0]=='t' and g[1][3]==B]           # three psi's
    prs=[]
    for g in th:
        i=[k for k in range(3) if g[1][k]==-1][0]; prs.append((i,g))
    for sgn in itertools.product((1,-1),repeat=2):
        cs=(1,)+sgn; ok=True
        for sg in SIG0:
            o=defaultdict(int)
            for c,(i,g) in zip(cs,prs):
                for c2,e2,_ in Qg(g+(1,),sg,0):
                    if isred(e2[0]): o[tuple(sorted([('x',i,1,1),e2[0]]))]+=c*c2
            ok&=not any(o.values())
        if ok: return [(c,i,g) for c,(i,g) in zip(cs,prs)]
    raise SystemExit("no sign")
YS={B:ysign(B) for B in (1,-1)}
def mulmono(p,q):                                  # product of polys of (ev,od)
    o=defaultdict(int)
    for (e1,o1),x in p.items():
        for (e2,o2),y in q.items():
            if set(o1)&set(o2): continue
            s=1; L=list(o1+o2)
            for i in range(len(L)):
                for j in range(i): s*=-1 if L[j]>L[i] else 1
            o[(tuple(sorted(e1+e2)),tuple(sorted(L)))]+=s*x*y
    return o
def Y(B,n):
    o=defaultdict(int)
    for c,i,g in YS[B]:
        for m in range(1,n): o[((('x',i,1,m),),(g+(n-m,),))]+=c
    return o
for lev in range(max(1,min(levs)-1),max(levs)+2):
    if time.time()-t0>TB: print("time: levels from",lev,"not done"); break
    # reduced model
    bas=monomials(w,NU2,lev,REDT)
    ker=nullspace(tensor(lambda m:(((sg,j),act(m,sg,j,isred)) for sg in SIG0 for j in range(lev)),bas),bas)
    dA=len(ker); want=sum(c for (b,l),c in F.items() if l==lev)
    # Prop 2: associated graded by psi-degree
    red=[dict(k) for k in ker]; gr=defaultdict(list)
    piv={}
    for r in red:                                  # echelon with key order (psi degree, monomial): leading = lowest degree
        while r:
            k=min(r,key=lambda z:(len(z[1]),z))
            if k in piv:
                f=r[k]
                for a,b in piv[k].items():
                    x=(r.get(a,0)-f*b)%P
                    if x: r[a]=x
                    else: r.pop(a,None)
            else:
                iv=pow(r[k],P-2,P); piv[k]={a:b*iv%P for a,b in r.items()}; break
    p2=[0,0,0]
    for k,q in piv.items():
        d=len(k[1]); low={a:b for a,b in q.items() if len(a[1])==d}; gr[d].append(low)
        for sg in SIG0:
            for j in range(lev):
                o=defaultdict(int)
                for m,v in low.items():
                    for a,b in act(m,sg,j,isred,'minus').items(): o[a]+=v*b
                p2[0]+=any(x%P for x in o.values())
        for j in range(1,lev):                     # diffeo t^j (t d/dt): x_n -> n x_{n-j}, theta_n -> (n-j) theta_{n-j}
            o=defaultdict(int)
            for (ev,od),v in low.items():
                for a,g in enumerate(ev):
                    if g[3]>j: o[(tuple(sorted(ev[:a]+ev[a+1:]+(g[:3]+(g[3]-j,),))),od)]+=v*g[3]
                for a,g in enumerate(od):
                    if g[2]>j:
                        h=g[:2]+(g[2]-j,); L=od[:a]+(h,)+od[a+1:]
                        if len(set(L))<len(L): continue
                        s=1
                        for x in range(len(L)):
                            for y in range(x): s*=-1 if L[y]>L[x] else 1
                        o[(ev,tuple(sorted(L)))]+=v*s*(g[2]-j)
            p2[1]+=any(x%P for x in o.values())
    for d,L in gr.items():                         # membership in span of monomials x^a Y^b
        span=[]
        a=(NU2-3*d)//2 if (NU2-3*d)%2==0 else -1
        for b4 in range(d+1):
            b5=d-b4
            if b4-b5!=w[3]: continue
            n=[(w[i]-d) for i in range(3)]
            if min(n)<0 or any(x%2 for x in n): continue
            n=[x//2 for x in n]
            def go(slots,lv,p):
                if not slots:
                    if lv==0: span.append(p)
                    return
                t,mn=slots[0]; same=len(slots)>1 and slots[1][0]==t
                for z in range(mn,lv+1):
                    q=mulmono(p,{((('x',t,1,z),),()):1}) if t<3 else mulmono(p,Y(1 if t==3 else -1,z))
                    rest=slots[1:]
                    if same: rest=[(t,z if t<3 else z+1)]+rest[1:]
                    go(rest,lv-z,q)
            go([(i,1) for i in range(3) for _ in range(n[i])]+[(3,2)]*b4+[(4,2)]*b5,lev,{((),()):1})
        r1=rank(span) if span else 0; r2=rank(span+L); p2[2]+=r2!=r1
    grd={d:len(L) for d,L in sorted(gr.items())}; exp={b:c for (b,l),c in sorted(F.items()) if l==lev}
    msg=f"level {lev}: dim A {len(bas)}, A^kappa {dA}, words {want}; Prop.2 failures (delta_-, diffeo, not in C[x,Y]) {p2}, gr by psi-degree {grd} formula by b {exp} {'OK' if grd==exp else 'DIFFERENT'}"
    if MODE==1:
        types=GENX+GENT
        def fullmon(wg,nu2,lv): return monomials(wg,nu2,lv,types)
        PB=fullmon(w,NU2,lev)
        def ideal(wg,nu2,lv):                      # span of mono*C_n (n>=2): rows
            rows=[]
            for n in range(2,lv+1):
                if nu2-4<0: break
                Ms=fullmon(wg,nu2-4,lv-n) if lv-n>0 or nu2==4 else []
                if nu2==4 and lv==n: Ms=[((),())] if not any(wg) else []
                for (ev,od) in Ms:
                    r=defaultdict(int)
                    for i in range(5):
                        for a in range(1,n): r[(tuple(sorted(ev+(('x',i,1,a),('x',i,-1,n-a)))),od)]+=1
                    rows.append(r)
            return rows
        def ech(rows):
            piv={}
            for r in rows:
                r={k:v%P for k,v in r.items() if v%P}
                while r:
                    k=max(r)
                    if k in piv:
                        f=r[k]
                        for a,b in piv[k].items():
                            x=(r.get(a,0)-f*b)%P
                            if x: r[a]=x
                            else: r.pop(a,None)
                    else:
                        iv=pow(r[k],P-2,P); piv[k]={a:b*iv%P for a,b in r.items()}; break
            return piv
        def reduce(r,piv):
            r={k:v%P for k,v in r.items() if v%P}; out={}
            while r:
                k=max(r)
                if k in piv:
                    f=r[k]
                    for a,b in piv[k].items():
                        x=(r.get(a,0)-f*b)%P
                        if x: r[a]=x
                        else: r.pop(a,None)
                else: out[k]=r.pop(k)
            return out
        I0=ech(ideal(w,NU2,lev)); free=[m for m in PB if m not in I0]       # basis of B at this weight
        eq=defaultdict(dict)
        for sg in KA:
            for j in range(lev):
                wg=tuple(a+b for a,b in zip(w,tuple(0 for _ in w)))
                # target weight = w + weight(Q); weight(Q)= weight(x)-weight(theta)
                (sg_,S),L=next(((k,v) for k,v in DT.items() if k[0]==sg)); i,s,c=L[0]; dw=[0]*5; dw[i]=2*s; dw=[a-b for a,b in zip(dw,S)]
                tw=tuple(a+b for a,b in zip(w,dw)); pv=ech(ideal(tw,NU2+1,lev-j))
                for m in free:
                    for k,v in reduce(act(m,sg,j),pv).items(): eq[(sg,j,k)][m]=v
        K=nullspace(list(eq.values()),free)
        img=[{m:v for m,v in k.items() if all(isred(g) for g in m[0]+m[1])} for k in K]
        ri=rank(img) if img else 0; both=rank(img+ker) if img or ker else 0
        msg+=f" | full: dim B {len(free)}, H {len(K)}, rank res {ri}, rank(res H + A^kappa) {both} {'OK' if len(K)==ri==both==dA==want else 'FAIL'}"
    print(msg,f" {time.time()-t0:.0f}s",flush=True)
