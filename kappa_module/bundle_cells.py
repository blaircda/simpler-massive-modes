"""so(8)xC^* content of W_E(nu) and Bott.  For each excess E: all (Lambda,nu,i) with 1<=i<=7 coming from some irreducible piece.  Outside this finite list H^i=0 for 1<=i<=7 automatically."""
import sys,itertools
from collections import defaultdict
RHO=(6,4,2,0); R5=(8,6,4,2,0)
VEC=[tuple(2*s if i==a else 0 for i in range(4)) for a in range(4) for s in (1,-1)]
SP=[s for s in itertools.product((1,-1),repeat=4) if s.count(-1)%2==0]
def fock(EM2):
    """F[E2][(p,b)] = weight multiplicities of Z at doubled excess E2, p variables, b of them fermions"""
    F=[defaultdict(lambda:defaultdict(int)) for _ in range(EM2+1)]; F[0][(0,0)][(0,0,0,0)]=1
    n=2
    while 2*(n-1)<=EM2:
        s=2*(n-1)
        for v in VEC:
            for e in range(s,EM2+1):
                for (p,b),f in list(F[e-s].items()):
                    g=F[e][(p+1,b)]
                    for w,c in list(f.items()): g[tuple(x+y for x,y in zip(w,v))]+=c
        n+=1
    l=1
    while 2*l-1<=EM2:
        s=2*l-1
        for v in SP:
            for e in range(EM2,s-1,-1):
                for (p,b),f in list(F[e-s].items()):
                    g=F[e][(p+1,b+1)]
                    for w,c in list(f.items()): g[tuple(x+y for x,y in zip(w,v))]+=c
        l+=1
    return F
def irr(f):
    # multiplicities by the Weyl numerator: mult(lam)=coefficient of e^{lam+rho} in f*Delta
    f=dict(f)
    for a in range(4):
        for b in range(a+1,4):
            for sb in (1,-1):
                r=[0]*4; r[a]=2; r[b]=2*sb; g=dict(f)
                for w,c in f.items():
                    u=tuple(x-y for x,y in zip(w,r)); g[u]=g.get(u,0)-c
                f=g
    return {w:c for w,c in f.items() if c and w[0]>=w[1]>=w[2]>=abs(w[3])}
def bott(N2,lam):
    a=[N2+8]+[x+r for x,r in zip(lam,RHO)]; b=[abs(x) for x in a]
    if len(set(b))<5: return None
    x=a[0]; o=a[1:]                      # o is dominant regular for D4: move x into place
    i=sum(1 for y in o if abs(y)>abs(x)) if x>0 or (x==0) else None
    if x>0: L=i
    elif x<0: L=8-sum(1 for y in o if abs(y)>abs(x))
    else: L=4
    if x>0 or x==0: s=o[:L if x>0 else 4]+[x]+o[L if x>0 else 4:]
    else: s=o[:8-L]+[-x]+o[8-L:]; s[-1]=-s[-1]
    # fix sign bookkeeping: number of minus signs must be even in total
    s=sorted(b,reverse=True); neg=sum(y<0 for y in a)%2
    if neg: s[4]=-s[4]
    if x==0: s=sorted(b,reverse=True)
    return tuple(y-r for y,r in zip(s,R5)),L
def bott_list(EM2):
    F=fock(EM2)
    for E2 in range(EM2+1):
        out=defaultdict(lambda:defaultdict(int)); dim=0; ir=0
        for (p,b),f in F[E2].items():
            dim+=sum(f.values()); I=irr(f)
            for lam,c in I.items():
                ir+=c
                for N2 in range(-8-lam[0]-6,lam[0]+6-8+1):
                    if (N2-lam[0])%2 : continue
                    r=bott(N2,lam)
                    if r and 1<=r[1]<=7: out[r[0]][(N2+2*p,r[1])]+=c
        print(f"E={E2/2} dim fibre {dim}, irreps {ir}; Lambda needed: {len(out)}")
        for L in sorted(out): print("   ",tuple(x/2 for x in L),"(nu,i):mult",{(k[0]/2,k[1]):v for k,v in sorted(out[L].items())} if E2<=4 else sorted({k[0]/2 for k in out[L]}))
def cells(E2,Fk):
    C=defaultdict(lambda:[0]*9)
    for (p,b),f in Fk[E2].items():
        for lam,c in irr(f).items():
            for N2 in range(-8-lam[0]-6-2*0,lam[0]+6-8+1):
                if (N2-lam[0])%2: continue
                r=bott(N2,lam)
                if r and 1<=r[1]<=7: C[(r[0],N2+2*p)][r[1]]+=c
    # add c_0 and c_8 for the same (Lambda,nu)
    I={p:None for p in ()}
    T=defaultdict(int)
    for (p,b),f in Fk[E2].items():
        for lam,c in irr(f).items(): T[(p,lam)]+=c
    for (L,nu2),v in C.items():
        if (nu2-L[0])%2==0: v[0]=T.get(((nu2-L[0])//2,L[1:]),0)
        lam8=L[1:4]+(-L[4],); N2=-16-L[0]
        if (nu2-N2)%2==0: v[8]=T.get(((nu2-N2)//2,lam8),0)
    return C
def all_cells(E2,lo):
    """cells(E2) and also the cells where only c_8 is non-zero, for nu>=lo/2"""
    Fk=fock(E2); C=dict(cells(E2,Fk))
    for (p,b),f in Fk[E2].items():
        for lam in irr(f):
            for N2 in range(lo-2*p,-16-lam[0]+1):
                if (N2-lam[0])%2==0: C.setdefault(((-N2-16,)+lam[:3]+(-lam[3],),N2+2*p),[0]*9)
    return {k:v for k,v in C.items() if k[1]>=lo}
if __name__=='__main__': bott_list(int(sys.argv[1]))
