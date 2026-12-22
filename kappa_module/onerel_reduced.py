"""PROOF_ONEREL.md sec. 1: reduced model with one g=1 field.  Indices A=0..4 (paper: 1..5).
Even fields x^A_n, odd fields psi_{AB,n} (A<B, without psi_45), n>=1.  Parameters kappa^{DE} with (D,E) in {(k,4),(k,5),(4,5)}, k=1..3, modes j>=0, commuting; Q is an odd derivation:
   Q psi_AB = eps_AB = sum_{C, D<E} eps_{ABCDE} x^C kappa^{DE},      Q x^E = -2 sum_{A<B,C<D} eps^{ABCDE} (d psi_AB) eps_CD .
Only monomials with g<=1 occur (g = number of x^4,x^5,psi_ij).
deformed=True: the s-deformed transformation of sec. 4 (x^4 -> u x^4, psi_i5 -> u psi_i5, psi_ij -> u psi_ij, kappa^{k4},kappa^{45} -> u kappa, u=1-s/t), divided by u for these fields.
Usage: onerel_reduced.py seconds w1..w5 [...]   (doubled weights, w4+w5=2): kernel of all kappa modes per level against T1 of onerel_formula.py"""
import sys,time,itertools
from collections import defaultdict
P=1048573; CC=[-2]            # CC[0]=0 is the control
def sgn(p):
    s=1
    for i in range(len(p)):
        for j in range(i): s*=-1 if p[j]>p[i] else 1
    return s
EPS5={p:sgn(p) for p in itertools.permutations(range(5))}
PAIRS=[(a,b) for a in range(5) for b in range(a+1,5) if (a,b)!=(3,4)]; PARS=[(k,3) for k in range(3)]+[(k,4) for k in range(3)]+[(3,4)]
isg=lambda f:(f[1]>2) if f[0]=='x' else f[2]<3
upow=lambda f:1 if (f[0]=='x' and f[1]==3) or (f[0]=='p' and (f[2]==4 or f[2]<3)) else 0       # power of u=1-s/t carried by a field
parpow=lambda D:1 if D[1]==3 or D==(3,4) else 0
def times_u(lst,k):             # lst: (coef,spow,tpow-shift) for u^k
    for _ in range(k): lst=[y for c,s,m in lst for y in ((c,s,m),(-c,s+1,m-1))]
    return lst
def variation(f,D,j,deformed):  # list of (coef, spow, evens, odds) ; modes >=1 automatically checked
    o=[]; n=f[-1]
    if D=='L':                      # diffeomorphism t^(j+1)d/dt: weight 1 on x, weight 0 on psi (even derivation; used only for the closure test)
        g=f[:-1]+(n-j,); return [] if n-j<1 else [(n,0,(g,),())] if f[0]=='x' else [(n-j,0,(),(g,))]
    def epsAB(A,B,u):           # (x^C kappa^D t^j) u^(powers): list (coef, spow, C, shift of the exponent)
        r=[]
        for C in range(5):
            e=EPS5.get((A,B,C)+D)
            if e: r+=[(e*c,s,C,m) for c,s,m in times_u([(1,0,j)],(parpow(D)+upow(('x',C)) if u else 0))]
        return r
    if f[0]=='p':
        A,B=f[1],f[2]
        for C in range(5):
            e=EPS5.get((A,B,C)+D)
            if not e: continue
            k=(parpow(D)+upow(('x',C))-upow(f)) if deformed else 0
            assert k>=0
            for c,s,m in times_u([(e,0,j)],k):
                if n-m>=1: o.append((c,s,(('x',C,n-m),),()))
        return o
    F=f[1]
    for (A,B) in PAIRS:
        rest=[a for a in range(5) if a not in (A,B,F)]
        if len(rest)!=2: continue
        C1,C2=rest; e=EPS5[(A,B,C1,C2,F)]
        for C in range(5):
            e2=EPS5.get((C1,C2,C)+D)
            if not e2: continue
            if C>2 and (B<3): continue                      # two g=1 fields: cannot come from a g<=1 field with these kappas (never reached for g=1)
            ua=upow(('p',A,B)) if deformed else 0; ub=(parpow(D)+upow(('x',C))-upow(f)) if deformed else 0
            if ub<0: raise ValueError('not divisible by u')
            # d(u^ua psi) * u^ub x kappa
            for c,s,m in times_u([(1,0,j)],ub):
                for ca,sa,ma in ([(1,0,0)] if ua==0 else [(1,0,0),(-1,1,-1)]):
                    # psi mode r -> exponent r+ma, derivative factor r+ma ; x mode q ; r+ma+q+m=n
                    for r in range(1,n-m-ma):
                        q=n-m-ma-r
                        if q<1 or r+ma==0: continue
                        o.append((CC[0]*e*e2*c*ca*(r+ma),s+sa,(('x',C,q),),(('p',A,B,r),)))
    return o
from functools import lru_cache
@lru_cache(maxsize=None)
def var(f,D,j,deformed): return tuple(variation(f,D,j,deformed))
def act(mono,D,j,deformed=False):   # -> {(spow,mono):coef}
    ev,od=mono; out=defaultdict(int)
    for i,g in enumerate(ev):
        if i and ev[i-1]==g: continue
        mult=ev.count(g); rest=ev[:i]+ev[i+1:]
        for cf,s,e2,o2 in var(g,D,j,deformed):
            if o2 and o2[0] in od: continue
            pos=sum(1 for y in od if y<o2[0]) if o2 else 0; out[(s,(tuple(sorted(rest+e2)),tuple(sorted(od+o2))))]+=mult*cf*(-1)**pos
    for i,g in enumerate(od):
        rest=od[:i]+od[i+1:]
        for cf,s,e2,o2 in var(g,D,j,deformed):
            if o2:                      # D='L'
                if o2[0] in rest: continue
                out[(s,(ev,tuple(sorted(rest+o2))))]+=cf*(-1)**(i+sum(1 for y in rest if y<o2[0]))
            else: out[(s,(tuple(sorted(ev+e2)),rest))]+=cf*(-1)**i
    return out
def wt(f): return tuple(2*int(i==f[1]) for i in range(5)) if f[0]=='x' else tuple(1-2*int(i in f[1:3]) for i in range(5))
def basis(w,lev):
    bg=[('x',a) for a in range(3)]+[p for p in (('p',a,b) for a in range(3) for b in (3,4))]; tg=[('x',3),('x',4)]+[('p',a,b) for a in range(3) for b in range(a+1,3)]; out=[]
    def modes(k,mn,lv,odd):
        if k==0: yield (); return
        for n in range(mn,lv+1):
            for r in modes(k-1,n+1 if odd else n,lv-n,odd): yield (n,)+r
    def rec(i,left,lv,ev,od,n1):
        if i==len(bg):
            if lv==0 and not any(left): out.append((tuple(sorted(ev)),tuple(sorted(od))))
            return
        f=bg[i]; W=wt(f+(1,)); odd=f[0]=='p'
        for k in range(lv+1):
            l=tuple(a-k*b for a,b in zip(left,W))
            # bounds: number of remaining fields controlled by nu
            if sum(l)<0: break
            for ms in modes(k,1,lv,odd):
                rec(i+1,l,lv-sum(ms),ev+[f+(n,) for n in ms] if not odd else ev,od+[f+(n,) for n in ms] if odd else od,n1)
    for f in tg:
        W=wt(f+(1,)); l=tuple(a-b for a,b in zip(w,W))
        for n in range(1,lev+1): rec(0,l,lev-n,[f+(n,)] if f[0]=='x' else [],[f+(n,)] if f[0]=='p' else [],n)
    return out
def nullity(B0,ops,deformed=False):    # kernel of all ops=(D,j) on span(B0); one row per (op, target monomial)
    import ctypes,numpy as np
    from kappa_module import _lib as _lib
    rows={}; ops=list(ops)
    for i,m in enumerate(B0):
        for D,j in ops:
            for (s,key),v in act(m,D,j).items():
                if v%P: rows.setdefault((D,j,key),[]).append((i,v%P))
    R=sorted(rows.items(),key=lambda x:(x[0][1],len(x[1]))); L=[r for _,r in R]
    if not L: return len(B0)
    ptr=np.cumsum([0]+[len(r) for r in L]).astype(np.int64); idx=np.array([i for r in L for i,_ in r],dtype=np.int32); val=np.array([v for r in L for _,v in r],dtype=np.int64)
    o=(ctypes.c_int*2)(); q=lambda z:z.ctypes.data_as(ctypes.c_void_p); _lib().rank2(len(L),len(L),len(B0),q(ptr),q(idx),q(val),ctypes.c_int64(P),o); return len(B0)-o[1]
if __name__=="__main__":
    from onerel_formula import T1
    TB=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); t0=time.time(); tot=bad=0
    for i in range(0,len(a),5):
        w=tuple(a[i:i+5]); f=T1(w); row=[]; mx=0; skip=[]; ctl=[]; last=0
        for lev in range(max(1,min(f)-1),max(f)+3):
            if time.time()-t0+3*last>TB: skip.append(lev); continue
            t1=time.time(); B0=basis(w,lev); mx=max(mx,len(B0))
            row.append((lev,nullity(B0,[(D,j) for D in PARS for j in range(lev)]),f.get(lev,0)))
            if len(ctl)<4 and lev>=min(f):
                nL=nullity(B0,[(D,j) for D in PARS for j in range(lev)]+[('L',j) for j in range(1,lev)]); nLo=nullity(B0,[('L',j) for j in range(1,lev)]); n45=nullity(B0,[(D,j) for D in PARS for j in range(lev) if D!=(3,4)]); CC[0]=0; var.cache_clear(); n0=nullity(B0,[(D,j) for D in PARS for j in range(lev)]); CC[0]=-2; var.cache_clear(); ctl.append((lev,nL,nLo,n45,n0))
            last=time.time()-t1
        ok=all(x[1]==x[2] for x in row); tot+=1; bad+=not ok
        print("weight",tuple(x/2 for x in w),"(n-1, invariants, count)",row,"equal",ok,"skipped",skip,"largest basis",mx,"; (n-1, with Diff_+ added [closure: no change], Diff_+ alone, without kappa^45, control Qx=0):",ctl,f"{time.time()-t0:.0f}s",flush=True)
    print("weights",tot,"wrong",bad)
