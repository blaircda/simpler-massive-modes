"""referee: reduced model of PROOF_ONEREL.md sec. 1, from the displayed vector formulas (not from epsilon tensors in the author's scripts), and the counts M, D, T1 (own code)."""
from sp import *
from fractions import Fraction
# fields: ('X',a) a=1..5 ; ('Y?') psi_iB = ('s',i,B) ; rho^k = ('r',k)
wx=lambda a:tuple(2*(a==i) for i in range(1,6)); wpsi=lambda a,b:tuple(1-2*(i in (a,b)) for i in range(1,6))
IJ={1:(2,3),2:(3,1),3:(1,2)}
def ty(name):
    if name[0]=='X': return (name,wx(name[1]),2,False,1)
    if name[0]=='s': return (name,wpsi(name[1],name[2]),1,True,1)
    if name[0]=='r': return (name,wpsi(*IJ[name[1]]),1,True,1)
RED=[ty(('X',a)) for a in range(1,6)]+[ty(('s',i,B)) for i in (1,2,3) for B in (4,5)]+[ty(('r',k)) for k in (1,2,3)]
RPAR=[(B,k) for B in (4,5) for k in (1,2,3)]+['lam']
eps3={(1,2,3):1,(2,3,1):1,(3,1,2):1,(1,3,2):-1,(3,2,1):-1,(2,1,3):-1}; e2={(4,5):1,(5,4):-1}
def crossk(par,j):          # (x x kappa_C)_i for kappa_C = e_k t^j if par==(C,k) : dict C,i -> list(coef, a)
    o={}
    if par!='lam':
        C,k=par
        for (i,a,kk),e in eps3.items():
            if kk==k: o.setdefault((C,i),[]).append((e,a))
    return o
QS=1        # overall switch: 0 = control Q x=0
def rvar(par,j,switch=None):
    X=crossk(par,j); sw=QS if switch is None else switch
    @lru_cache(None)
    def f(g):
        t,n=g; o=[]
        if t[0]=='s':                                    # Q psi_B = x x kappa_B
            return [(e,((('X',a),n-j),),()) for e,a in X.get((t[2],t[1]),()) if n-j>=1]
        def qrho(k):                                     # Q rho = lam x - x^4 kappa_4 - x^5 kappa_5 : list (coef, field)
            if par=='lam': return [(1,('X',k))]
            return [(-1,('X',par[0]))] if par[1]==k else []
        if t[0]=='r': return [(c,((x,n-j),),()) for c,x in qrho(t[1]) if n-j>=1]
        if not sw: return []
        def prod(c,dth,x):                               # c * (d theta) * x * t^j at mode n
            for m in range(1,n-j): o.append((c*m*sw,((x,n-j-m),),((dth,m),)))
        if t[1]<=3:                                      # Q x^l = 2 eps^{ijl} eps^{BC} d psi_iB (x x kappa_C)_j
            l=t[1]
            for (i,jj,ll),e in eps3.items():
                if ll!=l: continue
                for (B,C),z in e2.items():
                    for c,a in X.get((C,jj),()): prod(2*e*z*c,('s',i,B),('X',a))
        else:                                            # Q x^B = 2 eps^{BC}[ d psi_C . Q rho + d rho . (x x kappa_C) ]
            B=t[1]; C=9-B; z=e2[(B,C)]
            for k in (1,2,3):
                for c,x in qrho(k): prod(2*z*c,('s',k,C),x)
                for c,a in X.get((C,k),()): prod(2*z*c,('r',k),('X',a))
        return o
    return f
def diff(j):                # t^(j+1)d/dt: weight 1 on x, 0 on psi,rho ; even derivation
    def f(g):
        t,n=g
        if n-j<1: return []
        return [(n,((t,n-j),),())] if t[0]=='X' else [(n-j,(),((t,n-j),))]
    return f
# ---- counts, own code: Laurent-free polynomials as dict
def pmul(a,b):
    o=defaultdict(int)
    for i,x in a.items():
        for j,y in b.items(): o[i+j]+=x*y
    return {k:v for k,v in o.items() if v}
def gauss(ms):              # q-multinomial by the Pascal recursion on two-row binomials
    @lru_cache(None)
    def bn(n,k):
        if k<0 or k>n: return ()
        if k==0 or k==n: return ((0,1),)
        o=defaultdict(int)
        for e,c in bn(n-1,k-1): o[e]+=c
        for e,c in bn(n-1,k): o[e+k]+=c
        return tuple(o.items())
    r={0:1}; n=0
    for m in ms: n+=m; r=pmul(r,dict(bn(n,m)))
    return r
@lru_cache(None)
def _M(c):
    if min(c)<0: return ()
    b=c[3:]; s=sum(c)+sum(b)+sum(x*(x-1)//2 for x in b); return tuple((k+s,v) for k,v in gauss(c).items())
def M(c): return dict(_M(tuple(c)))
def D(c,ne=3):
    o=defaultdict(int)
    for s in range(5):
        d=list(c); d[s]-=1
        for k,v in M(d).items(): o[k+1]+=v
    for k,v in M(c).items(): o[k]-=v
    r={}; run=0
    if not o: return {}
    for k in range(min(o),max(o)+1):
        run+=o.get(k,0)
        if run: r[k]=run
    assert run==0; return r
def contents(w):            # doubled weight; g=w4+w5 (in units) ; weight = g S + sum n e + b (h-e)
    g=(w[3]+w[4])//2; v=[w[0]+g,w[1]+g,w[2]+g,w[3]-g,w[4]-g]; o=[]
    for b4 in range(0,max(v[:3])+1):
        b5=b4-v[4]                 # weight of Y_4 on axis5 doubled = +1, axis4 -1
        if b5<0 or b5-b4!=v[3]: continue
        n=[x-b4-b5 for x in v[:3]]
        if min(n)>=0 and not any(x%2 for x in n): o.append(tuple(x//2 for x in n)+(b4,b5))
    return o
def T1(w):
    assert w[3]+w[4]==2; o=defaultdict(int)
    for c in contents(w):
        for k,v in D(c).items(): o[k]+=v
    return {k:v for k,v in sorted(o.items()) if v}
def T0(w):
    assert w[3]+w[4]==0; o=defaultdict(int)
    for c in contents(w):
        for k,v in M(c).items(): o[k]+=v
    return {k:v for k,v in sorted(o.items()) if v}
# ---- translation full -> reduced
SG=None
def tograde(h):
    """drop negative-degree coordinates and psi_45, rename theta_S -> sign*psi_AB (signs and scale fixed in full_signs.py by comparing Q)"""
    global SG
    if SG is None:
        from signs import SG as s; SG=s
    o=defaultdict(int)
    for (ev,od),v in h.items():
        if any(t[2]<0 for t,_ in ev): continue
        ev2=tuple(sorted((('X',t[1]+1),n) for t,n in ev)); L=[]; c=v*pow(SG['x'],len(ev),P); ok=True
        for t,n in od:
            m=tuple(i+1 for i in range(5) if t[1][i]<0)
            if len(m)!=2 or m==(4,5): ok=False; break
            nm,s=SG[m]; L.append((nm,n)); c*=s
        if not ok: continue
        r=osort(L)
        if r: o[(ev2,r[0])]+=c*r[1]
    return {k:v%P for k,v in o.items() if v%P}
