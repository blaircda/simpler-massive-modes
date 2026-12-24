"""Cohomology of the homogeneous bundles W_E(nu) on the quadric Q^8 = SO(10)/P, isotypic part of a small irrep V.
W = M/(x_1) = Fock space Z of x_n (n>=2), S_l (l>=1) times phi^N; f_b (8 commuting operators) act on it.  E = sum(level) - nu is fixed by everything.
mult of V in H^i(Q^8,W_E(nu)) = H^i of (Lambda^i u^* x V^* x Z)^{so(8)}, d = sum_b e_b^* f_b.  Computed on weight-0 cochains; so(8) invariance by the four raising operators."""
import sys,itertools,time,random
from functools import lru_cache
import kappa_module as km
from kappa_module import P,V,KETS,KETSc,comp,neg,vec,canon,inv,B,apply,RM,ranks,monos
def Fgen(beta,c=1):
    a0=[i for i in range(4) if beta[i]][0]; g0=(a0,beta[a0]>0); bot=neg(beta)
    MB={}
    for s in KETS:
        for a in range(4):
            for sg in (1,-1):
                r=comp([g0,(a,sg==-1)],s)
                if r: MB.setdefault(r[0],[]).append((s,vec(a,sg),r[1]))
    BIL={}
    for mu in V:
        a=[i for i in range(4) if mu[i]][0]
        for s in KETS:
            r=comp([g0,(a,mu[a]>0)],s)
            if r: BIL.setdefault(mu,[]).append((neg(r[0]),s,r[1]*B[neg(r[0])]))
    def dy(g):
        _,n,mu=g; out=[]
        for r in range(2,n):
            if mu==bot:
                for a in range(4): out.append(((('y',r,vec(a,1)),('y',n+1-r,vec(a,-1))),(),1))
        for m in range(2,n):
            j=n-m; out.append(((('y',j+1,beta),('y',m,mu)),(),-n*inv(j+1)))
        for l in range(1,n):
            for (s1,s2,k) in BIL.get(mu,[]): out.append(((),(('e',l,s1),('e',n-l,s2)),c*(n-l)*k))
        return out
    def de(g):
        _,n,s1=g; out=[]
        for r in range(2,n+1):
            l=n+1-r
            for (s,mu,k) in MB.get(s1,[]): out.append(((('y',r,mu),),(('e',l,s),),k))
            out.append(((('y',r,beta),),(('e',l,s1),),-1))
        for l in range(1,n): out.append(((('y',n-l+1,beta),),(('e',l,s1),),-l*inv(n-l+1)))
        return out
    return dy,de
BE=sorted(V,reverse=True); IX={b:i for i,b in enumerate(BE)}
def setc(c):
    global FB; FB=[Fgen(b,c) for b in BE]
setc(1)
RY=[km.raise_ops(k) for k in range(4)]
ROOT=[(0,1,-1),(1,2,-1),(2,3,-1),(2,3,1)]
RE=[{IX[vec(a,1)]:[(IX[vec(b,-sb)],-1)],IX[vec(b,sb)]:[(IX[vec(a,-1)],1)]} for a,b,sb in ROOT]   # action on e_beta^*
@lru_cache(None)
def fm(b,m): return tuple(apply(m,*FB[b]).items())
@lru_cache(None)
def rm(k,m): return tuple(apply(m,*RY[k]).items())
def wedge(b,I):
    if b in I: return None
    J=tuple(sorted(I+(b,))); return J,(-1)**J.index(b)
def rI(k,I):
    out=[]
    for i,b in enumerate(I):
        for b2,c in RE[k].get(b,[]):
            r=wedge(b2,I[:i]+I[i+1:])
            if r: out.append((r[0],c*r[1]*(-1)**i))
    return out
wt=lambda I:tuple(sum(BE[b][j] for b in I) for j in range(4))
# --- coefficient modules V^*: list of basis (label, N2 charge, so8 weight), fV(b)->, rV(k)->
TRIV={'basis':[((),0,(0,0,0,0))],'f':lambda b,v:[],'r':lambda k,v:[]}
def rep10():
    basis=[('+',2,(0,)*4)]+[(b,0,BE[b]) for b in range(8)]+[('-',-2,(0,)*4)]     # like phi, x_1^i, (x^-): f_b phi=b.x, f_b x^mu=b^mu phi'
    f=lambda b,v:[(b,1)] if v=='+' else ([('-',1)] if v!='-' and BE[v]==neg(BE[b]) else [])
    r=lambda k,v:[] if v in('+','-') else [(IX[w],c) for w,c in RM[k][0].get(BE[v],[])]
    return {'basis':basis,'f':f,'r':r}
def rmat_spin(kets):
    out=[]
    for a,b,sb in ROOT:
        em={}
        for s in kets:
            r=comp([(b,sb==1),(a,True)],s)
            if r: em.setdefault(r[0],[]).append((s,r[1]))
        out.append(em)
    return out
def rep16(top):        # top='s': N=+1/2 part transforms like S (8s), N=-1/2 like the other chirality; f_b s_+ = bslash s_-
    A,C=(KETS,KETSc) if top=='s' else (KETSc,KETS); ra,rc=rmat_spin(A),rmat_spin(C)
    basis=[(('+',s),1,neg(s)) for s in A]+[(('-',s),-1,neg(s)) for s in C]
    fb=[]
    for b in BE:
        a0=[i for i in range(4) if b[i]][0]; m={}
        for s in C:
            r=comp([(a0,b[a0]>0)],s)
            if r: m.setdefault(r[0],[]).append((s,r[1]))
        fb.append(m)
    f=lambda b,v:[(('-',s),c) for s,c in fb[b].get(v[1],[])] if v[0]=='+' else []
    r=lambda k,v:[((v[0],s),c) for s,c in (ra if v[0]=='+' else rc)[k].get(v[1],[])]
    return {'basis':basis,'f':f,'r':r}
def cochains(VR,E2,nu2,i):
    """weight-0 cochains e_I^* v m : N(I^*)=+i, N(v), N(m)=-i-N(v); p=nu-N(m); D=E+p"""
    out=[]
    for v,Nv,wv in VR['basis']:
        N2=-2*i-Nv
        if (nu2-N2)%2: continue
        p=(nu2-N2)//2
        if p<0: continue
        D2=E2+2*p
        for I in itertools.combinations(range(8),i):
            w=wt(I)                                    # e_beta^* has weight -beta
            for m in mon(D2,p,tuple(a-b for a,b in zip(w,wv))): out.append((I,v,m))
    return out
@lru_cache(None)
def mon(D2,p,w):
    return tuple(monos(D2,p,w))
def cols(VR,C,op):
    rows={}
    for j,x in enumerate(C):
        for k,c in op(VR,x).items():
            if c%P: rows.setdefault(k,{})[j]=c%P
    return list(rows.values())
def dop(VR,x):
    I,v,m=x; o={}
    for b in range(8):
        r=wedge(b,I)
        if not r: continue
        for m2,c in fm(b,m): k=(r[0],v,m2); o[k]=(o.get(k,0)+c*r[1])%P
        for v2,c in VR['f'](b,v): k=(r[0],v2,m); o[k]=(o.get(k,0)+c*r[1])%P
    return o
def rop(k0):
    def op(VR,x):
        I,v,m=x; o={}
        for J,c in rI(k0,I): k=(k0,J,v,m); o[k]=(o.get(k,0)+c)%P
        for v2,c in VR['r'](k0,v): k=(k0,I,v2,m); o[k]=(o.get(k,0)+c)%P
        for m2,c in rm(k0,m): k=(k0,I,v,m2); o[k]=(o.get(k,0)+c)%P
        return o
    return op
def lin(op,VR,vec_):
    o={}
    for x,c in vec_.items():
        for k,c2 in op(VR,x).items(): o[k]=(o.get(k,0)+c*c2)%P
    return {k:v for k,v in o.items() if v}
def coh(VR,E2,nu2,maxdim=60000):
    inv_,ker,dims=[],[],[]
    for i in range(9):
        C=cochains(VR,E2,nu2,i); dims.append(len(C))
        if len(C)>maxdim: return None,dims
        if not C: inv_.append(0); ker.append(0); continue
        R=[r for k in range(4) for r in cols(VR,C,rop(k))]
        D=cols(VR,C,dop) if i<8 else []
        r0,r1=ranks(R,D,len(C)); inv_.append(len(C)-r0); ker.append(len(C)-r1)
    H=[ker[i]-((inv_[i-1]-ker[i-1]) if i else 0) for i in range(9)]
    return (H,inv_),dims
def selftest():
    random.seed(1); bad=0; n=0
    for name,VR in (('1',TRIV),('10',rep10()),('16s',rep16('s')),('16c',rep16('c'))):
        for t in range(40):
            i=random.randrange(0,6); E2=random.randrange(3,9); w=None
            Nvs=random.choice(VR['basis']); p=random.randrange(1,4)
            ms=mon(E2+2*p,p,random.choice([(0,0,0,0),(2,0,0,0),(1,1,1,1),(1,1,1,-1),(2,2,0,0)]))
            if not ms: continue
            I=tuple(sorted(random.sample(range(8),i))); x={(I,Nvs[0],random.choice(ms)):1}; n+=1
            y=lin(dop,VR,x)
            if lin(dop,VR,y): bad+=1; print("d^2!=0",name)
            for k in range(4):
                a=lin(rop(k),VR,y); b={}
                for (k0,J,v,m),c in lin(rop(k),VR,x).items(): b[(J,v,m)]=c
                b={(k,)+q:c for q,c in lin(dop,VR,b).items()}
                if a!=b: bad+=1; print("[R,d]!=0",name,k)
    print("self test: d^2=0 and [so(8),d]=0 on",n,"random cochains, failures",bad)
if __name__=='__main__':
    if sys.argv[1]=='test': selftest(); sys.exit()
    VR={'1':TRIV,'10':rep10(),'16s':rep16('s'),'16c':rep16('c')}[sys.argv[1]]
    E2=int(sys.argv[2]); nus=range(int(sys.argv[3]),int(sys.argv[4])+1); TB=float(sys.argv[5])
    if len(sys.argv)>6: setc(int(sys.argv[6]))
    t0=time.time()
    for nu2 in nus:
        if time.time()-t0>TB: print("time"); break
        r,d=coh(VR,E2,nu2)
        if r is None: print(f"V={sys.argv[1]} E={E2/2} nu={nu2/2} too large",d); continue
        if any(r[1]): print(f"V={sys.argv[1]} E={E2/2} nu={nu2/2} n={(E2+nu2)/2+1:g} H^i={r[0]} C^i={r[1]} chi={sum((-1)**i*x for i,x in enumerate(r[0]))} [{max(d)}] {time.time()-t0:.0f}s",flush=True)
