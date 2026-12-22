"""referee (1): closure of the seven reduced symmetries, exact mod p, on every generator (x^4,x^5,rho included), random kappa_4,kappa_5,lambda with all modes 0..3.
Q^2 = L_xi + Q_{kappa''} with xi=c x.(k4 x k5), kappa''_D as in PROOF_HOOK sec.1, and lambda'' = c[ al eps^{BC}(d psi_B.k_C) lambda + be d rho.(k4 x k5) ]; al, be are SOLVED for, then checked on all generators."""
import random,itertools
from model import *
random.seed(3); JM=3; c=2
kap={(B,k):[random.randrange(P) for _ in range(JM+1)] for B in (4,5) for k in (1,2,3)}; kap['lam']=[random.randrange(P) for _ in range(JM+1)]
var={(D,j):rvar(D,j) for D in RPAR for j in range(JM+1)}
def Q(p):
    o=defaultdict(int)
    for (D,j),f in var.items():
        for k,v in derive(p,f,True).items(): o[k]=(o[k]+kap[D][j]*v)%P
    return {k:v for k,v in o.items() if v}
def cr(a,b):                 # cross product of vector power series (lists)
    r={k:[0]*(2*JM+1) for k in (1,2,3)}
    for (i,j,k),e in eps3.items():
        for x in range(JM+1):
            for y in range(JM+1): r[i][x+y]=(r[i][x+y]+e*a[j][x]*b[k][y])%P
    return r
K4={k:kap[(4,k)] for k in (1,2,3)}; K5={k:kap[(5,k)] for k in (1,2,3)}; NN=cr(K4,K5); K={4:K4,5:K5}
def add(o,p,c0=1):
    for k,v in p.items(): o[k]=(o.get(k,0)+c0*v)%P
def lmul(odd,p,c0):          # (odd or even field) times p from the left
    o={}
    for (e,d),v in p.items():
        r=osort(odd[1]+d)
        if r: o[(tuple(sorted(odd[0]+e)),r[0])]=v*c0*r[1]%P
    return o
def rhs(g,al,be,hook=True):
    """L_xi + Q_kappa'' on generator g=(name,n)"""
    p={(((g,),()) if g[0][0]=='X' else ((),(g,))):1}; o={}; n=g[1]
    # xi_m = c sum_k sum_a x^k_a N^k_{m-a}
    for k in (1,2,3):
        for a in range(1,n+1):
            for y in range(2*JM+1):
                m=a+y
                if m<n+1: add(o,lmul(((( ('X',k),a),),()),derive(p,diff(m),False),c*NN[k][y]))
    def par(D,coefs):        # coefs: list (mode j, odd field, coefficient)
        for j,fld,co in coefs:
            if j<n+1: add(o,lmul(((),(fld,)),derive(p,rvar(D,j),True),co))
    # kappa''_D = c[ eps^{BC}(d psi_B.k_C) k_D - d psi_D x N ]
    S=[(m+x,(('s',i,B),m),z*m*K[C][i][x]) for (B,C),z in e2.items() for i in (1,2,3) for m in range(1,n+1) for x in range(JM+1)]
    for D in (4,5):
        for k in (1,2,3):
            par((D,k),[(j+y,f,c*co*K[D][k][y]) for j,f,co in S for y in range(JM+1)])
            par((D,k),[(m+y,(('s',a,D),m),-c*e*m*NN[b][y]) for (kk,a,b),e in eps3.items() if kk==k for m in range(1,n+1) for y in range(2*JM+1)])
    par('lam',[(j+y,f,c*al*co*kap['lam'][y]) for j,f,co in S for y in range(JM+1)])
    par('lam',[(m+y,(('r',k),m),c*be*m*NN[k][y]) for k in (1,2,3) for m in range(1,n+1) for y in range(2*JM+1)])
    return {k:v%P for k,v in o.items() if v%P}
gens=[(t[0],n) for t in RED for n in (1,2,4,5)]; Q2={g:Q(Q({(((g,),()) if g[0][0]=='X' else ((),(g,))):1})) for g in gens}
good=[(al,be) for al in range(-3,4) for be in range(-3,4) if all(rhs(g,al,be)==Q2[g] for g in gens if g[0]==('r',1))]
print("(alpha,beta) solved on rho^1:",good)
for al,be in good: print("  violated on generators:",[g for g in gens if rhs(g,al,be)!=Q2[g]],"of",len(gens),"; nontrivial",sum(bool(v) for v in Q2.values()))
print("  control lambda''=0: violated on",sorted({g[0] for g in gens if rhs(g,0,0)!=Q2[g]}))
