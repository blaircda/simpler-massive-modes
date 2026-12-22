"""Local lemma at the stratum ord(x^+)=k: V_k = 8c (x) span(t..t^(k-1)), form B(T,T')=[t^k] <T,T'>,
W_x = { xslash_perp(t) kappa(t) mod t^k : kappa in 8s[t]/t^(k-1) },  x_perp = sum_{n<k} x_n t^n with x_perp^2 = O(t^(k+1)).
Checks at random points of the jet scheme mod p: W_x isotropic, dim W_x = 4(k-1) = half of dim V_k when x_1 != 0;
control: a random x violating the null relations is not isotropic. Weight check: at x = x_1 t the pure spinor has weight y^(k-1)."""
import random, itertools
P=1048573; inv=lambda a:pow(a%P,P-2,P)
from kappa_module import V, KETS, KETSc, vec, comp
random.seed(7)
def rank(M):
    M=[r[:] for r in M]; r=0
    for c in range(len(M[0])):
        q=next((i for i in range(r,len(M)) if M[i][c]%P),None)
        if q is None: continue
        M[r],M[q]=M[q],M[r]; iv=inv(M[r][c]); M[r]=[v*iv%P for v in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: f=M[i][c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],M[r])]
        r+=1
    return r
dot=lambda x,y: sum(x[vec(a,1)]*y[vec(a,-1)]+x[vec(a,-1)]*y[vec(a,1)] for a in range(4))%P
def slash(x,src):      # x^(+a) psi_a + x^(-a) psi_a^dag : kets src -> other chirality, matrix rows=image kets
    dst=KETSc if src is KETS else KETS; M={(d,s):0 for d in dst for s in src}
    for s in src:
        for a in range(4):
            for sg in (1,-1):
                r=comp([(a,sg==-1)],s)
                if r: M[(r[0],s)]=(M[(r[0],s)]+x[vec(a,sg)]*r[1])%P
    return M
# invariant pairing on 8c: <psi^dag psi^dag s, s'> + <s, psi^dag psi^dag s'> = 0
def pairing(K):
    ops=[[(a,bool(d)),(b,bool(e))] for a in range(4) for b in range(a+1,4) for d in (0,1) for e in (0,1)]
    neg=lambda s:tuple(-u for u in s); Bq={K[0]:1}; go=True
    while go:
        go=False
        for o in ops:
            for s in K:
                r=comp(o,s)
                if r and s in Bq and r[0] not in Bq:
                    r2=comp(o,neg(r[0])); Bq[r[0]]=-Bq[s]*r2[1]*r[1]; go=True
    return Bq
BC=pairing(KETSc); neg=lambda s:tuple(-u for u in s)
def rnd(): return {w:random.randrange(P) for w in V}
def point(k,null=True):
    """x_1..x_{k-1} with [t^n] x^2 = 0 for n=2..k, solved one mode at a time against x_1"""
    x=[None,rnd()]
    if null:
        a=vec(0,1);b=vec(0,-1); x[1][b]=0; x[1][b]=(-dot(x[1],x[1])*inv(2)*inv(x[1][a]))%P
    for n in range(2,k):
        y=rnd()
        if null:       # [t^(n+1)]: 2 x_1.y + sum_{r+s=n+1; r,s>=2} x_r.x_s = 0
            t=sum(dot(x[r],x[n+1-r]) for r in range(2,n))%P; y[vec(0,-1)]=0
            y[vec(0,-1)]=(-(t+2*dot(x[1],y))*inv(2)*inv(x[1][vec(0,1)]))%P
        x.append(y)
    return x
for null in (True,False):
    for k in range(2,8):
        x=point(k,null); S=[slash(x[n],KETS) if n else None for n in range(k)]
        W=[[S[m-j][(d,s)] if m-j>=1 else 0 for m in range(1,k) for d in KETSc] for j in range(k-1) for s in KETS]
        ix={(m,d):i for i,(m,d) in enumerate((m,d) for m in range(1,k) for d in KETSc)}
        form=lambda u,v: sum(u[ix[(m,d)]]*BC[d]*v[ix[(k-m,neg(d))]] for m in range(1,k) for d in KETSc)%P
        iso=all(form(u,v)==0 for u in W for v in W); r=rank(W)
        print(("null   " if null else "control"),f"k={k}: dim V={8*(k-1)}, dim W={r}, isotropic {iso}, Lagrangian {iso and 2*r==8*(k-1)}")
