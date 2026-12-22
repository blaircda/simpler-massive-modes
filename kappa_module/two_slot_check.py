"""Two-slot sectors at the first two levels where [k=3] can be nonzero (D-2N = 3, 4 for integer N; 3.5, 4.5 for half-integer N),
leading-order model of PROOF_RANGE.md section 5 (exact rationals).  Reads no data.
x slots are expanded in the FREE null coordinate v = x_perp(tau)/tau, tau = -phi/z (normalised tau = -1/2), not in the
slice coordinate x_1 (x_1^2 = O(phi^2)): the y_m function is fx(m,k) + m(-1/2)^(m-1).  The first version used fx(m,k)
and so treated x1slash x1slash T and x_1.x_1 as zero; that error made two 8c blocks look like an obstruction
(review/REVIEW_K3.md, F1).  S-slot functions and antisymmetric xx rows are unchanged by the correction.
Slot functions as in PROOF_RANGE.md section 3 (x slot: lead level 1, then levels 3,4,...; S slot: lead 1, then 2,3,...).
Sectors and so(8) types (E_1 coefficient functions on k1+k2=K, k_i>=2; S's anticommute, x's commute):
  SS singlet : antisymmetric functions; targets (1,l)-(l,1), plus k1-k2 (the Gamma_{4,2} correction; <lead,lead>=0)
  SS 28      : symmetric functions;     targets (1,1), (1,l)+(l,1)
  SS 35      : antisymmetric functions; targets (1,l)-(l,1)
  xS 8c      : all functions;           targets (1,l_S), (l_x,1), plus -3(k_x-1)+(k_S'-2) (Gamma_{3,2}; vslash vslash T=0)
  xx singlet : symmetric functions;     targets (1,l)+(l,1)  (<v,v>=0, no correction)
  xx 28      : antisymmetric functions; targets (1,l)-(l,1)  (x1^x1=0, no correction)
Prints #targets, dim of the function space, and the corank of the targets in it (= deficit of this sector at leading order)."""
from fractions import Fraction as Q
import sys
KM=40
def mul(a,b):
    c=[Q(0)]*(KM+1)
    for i,x in enumerate(a):
        if x:
            for j in range(KM+1-i): c[i+j]+=x*b[j]
    return c
t=[Q(0)]*(KM+1); t[1]=Q(1)
for _ in range(KM): q=mul(t,t); t=[(Q(1) if i==1 else Q(0))-q[i] for i in range(KM+1)]
pw=[[Q(1)]+[Q(0)]*KM]
for m in range(KM): pw.append(mul(pw[-1],t))
g=[2*x for x in t]; g[0]=Q(1); gi=[Q(1)]+[Q(0)]*KM
for i in range(1,KM+1): gi[i]=-sum(g[j]*gi[i-j] for j in range(1,i+1))
lS=mul(t,gi)
fx=lambda l,k: Q(1) if l==1 else pw[l][k]/pw[2][k]          # x slot, mode k
fS=lambda l,k: Q(1) if l==1 else pw[l-1][k-1]/lS[k-1]       # S slot, k = k' >= 2
fxv=lambda l,k: Q(1) if l==1 else fx(l,k)+l*Q(-1,2)**(l-1)   # x slot in the free null coordinate v
def rank(rows):
    A=[r[:] for r in rows]; r=0
    for c in range(len(A[0]) if A else 0):
        p=next((i for i in range(r,len(A)) if A[i][c]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for i in range(r+1,len(A)):
            if A[i][c]: f=A[i][c]/A[r][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        r+=1
    return r
def sector(name,K,R):
    """R = r_max: products (1,l) have level 1+l <= r_max"""
    pts=[(k,K-k) for k in range(2,K-1)]
    lv=range(2,R) if name.startswith('SS') else range(3,R)          # level of the non-lead slot, r = 1 + l <= r_max
    sym=lambda F,s:[F(p)+s*F((p[1],p[0])) for p in pts]
    if name=='SS singlet': basis=-1; T=[sym(lambda p,l=l:fS(1,p[0])*fS(l,p[1]),-1) for l in lv]+[[Q(p[0]-p[1]) for p in pts]]
    elif name=='SS 28':    basis=1;  T=[[Q(1)]*len(pts)]+[sym(lambda p,l=l:fS(l,p[1]),1) for l in lv]
    elif name=='SS 35':    basis=-1; T=[sym(lambda p,l=l:fS(l,p[1]),-1) for l in lv]
    elif name=='xx singlet': basis=1; T=[sym(lambda p,l=l:fxv(l,p[1]),1) for l in lv]
    elif name=='xx 28':    basis=-1; T=[sym(lambda p,l=l:fx(l,p[1]),-1) for l in lv]
    else:
        basis=0; T=[[fS(l,K-p[0]) for p in pts] for l in range(2,R)]+[[fxv(l,p[0]) for p in pts] for l in range(3,R)]+[[Q(-3*(p[0]-1)+(K-p[0]-2)) for p in pts]]
    if basis: B=[sym(lambda p,j=j:Q(p[0]==j),basis) for j in range(2,K-1)]; dim=rank(B)
    else: dim=len(pts)
    T=[v for v in T if any(v)]
    return len(T),dim,len(T)-rank(T)
if __name__=="__main__":
    print("level (1: D-2N=3 or 3.5, 2: D-2N=4 or 4.5) | sector | K: (targets, dim, corank = relations among targets)")
    for lev in (1,2):
        for name in ('SS singlet','SS 28','SS 35','xS 8c','xx singlet','xx 28'):
            e=2 if name.startswith('SS') else (1 if name.startswith('xS') else 0); out=[]
            for N2 in range(6,24):
                if (N2+e)%2: continue                   # tensor sectors have integer N, the spinor sector half-integer N
                D2=2*N2+6+(e%2)+2*(lev-1)               # D = 2N+3 (+1/2 for half-integer N), then the next level
                K=(D2+e)//2; R=(D2-N2-2)//2             # r_max = D-N-1
                out.append(f"K{K}(N={N2/2:g}):{sector(name,K,R)}")
            print(f"{lev} | {name:10s} |"," ".join(out),flush=True)
