"""Pointwise test of the two-variable leading-order rows against the module, 8c block, D=2N+off/2.
1. Module (mod p): kernel of the block p0=2, as coefficients a(k_x,k_S) of one fixed monomial type x^mu S^s.
2. Rows in the FREE null coordinate v = x_perp(tau)/tau (tau=-phi/z), not in the slice coordinate x_1 (x_1^2 = O(phi^2)):
   (v, S'_l): fS ;  (y_m, vslash T): fx(m,k)+m(-1/2)^(m-1) ;  Gamma_{3,2}: ell = -3(k_x-1)+(k'-2).
   Per-point normalisation by the true leads: x slot [t^k] t (1+t)^(-k) = -k [s^k] t^2 ; S slot lS (a constant multiple).
   The old rows fx(m,k) (slice coordinate, used in the first version of K3.md section 4) are printed for comparison.
   Correction from review/REVIEW_K3.md, F1-F2.
Reads no data.  Usage: first_level_8c.py N2 [off = 2(D-2N), default 7]   (N2 = 2N, odd)"""
import sys
from fractions import Fraction as Q
import kappa_module as km
from two_slot_check import fx,fS,pw,lS
P=km.P
def nullspace(rows,n):
    piv={}
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        while r:
            c=min(r)
            if c not in piv:
                iv=pow(r[c],P-2,P); piv[c]={k:v*iv%P for k,v in r.items()}; break
            f=r[c]
            for k,v in piv[c].items():
                x=(r.get(k,0)-f*v)%P
                if x: r[k]=x
                else: r.pop(k,None)
    # back-substitute: reduced echelon
    cols=sorted(piv,reverse=True)
    for c in cols:
        for c2 in list(piv):
            if c2!=c and c in piv[c2]:
                f=piv[c2][c]; 
                for k,v in piv[c].items(): piv[c2][k]=(piv[c2].get(k,0)-f*v)%P
                piv[c2]={k:v for k,v in piv[c2].items() if v}
    free=[c for c in range(n) if c not in piv]; out=[]
    for f in free:
        v=[0]*n; v[f]=1
        for c,r in piv.items(): v[c]=(-r.get(f,0))%P
        out.append(v)
    return out
N2=int(sys.argv[1]); D2=2*N2+(int(sys.argv[2]) if len(sys.argv)>2 else 7); lam=(1,1,1,-1); K=(D2+1)//2
B=km.monos(D2,2,lam); R=[]
for k in range(4): o=km.raise_ops(k); R+=km.build(B,[km.apply(m,*o) for m in B])
p=(N2-lam[0])//2+1; dy,de=km.F_ops(777,p>1); pl=[{m:1} for m in B]
for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
ker=nullspace(R+km.build(B,pl),len(B))
print(f"N={N2/2}, D={D2/2}, K={K}: E_1 monomials {len(B)}, module kernel dimension {len(ker)}")
v=ker[0]; typ={}
for c,m in enumerate(B):
    (ys,es)=m; key=(ys[0][2],es[0][2]); typ.setdefault(key,{})[(ys[0][1],es[0][1])]=v[c]
key=max(typ,key=lambda t:sum(1 for x in typ[t].values() if x)); a=typ[key]
pts=[(kx,K-kx) for kx in range(2,K-1)]                     # (k_x, k'), k' = k_S + 1
amod=[a.get((kx,kp-1),0) for kx,kp in pts]
nz=lambda L:next(x for x in L if x)
norm=lambda L:[x*pow(nz(L),P-2,P)%P for x in L]
print("module kernel a(k_x,k'), one monomial type",key,", normalised:",norm(amod))
# model
R_=(D2-N2-2)//2
rows=[[fS(l,kp) for kx,kp in pts] for l in range(2,R_)]+[[fx(l,kx) for kx,kp in pts] for l in range(3,R_)]
from two_slot_check import rank
from fractions import Fraction
n=len(pts)
ell=[Fraction(-3*(kx-1)+(kp-2)) for kx,kp in pts]
lead=[-kx*pw[2][kx]*lS[kp-1] for kx,kp in pts]       # true lead product: x slot [t^k] t (1+t)^(-k) = -k [s^k] t^2
# 3. pair the module's invariant function (normalised by the true leads) with each leading row
am=[a.get((kx,kp-1),0) for kx,kp in pts]
def modp(x): return (x.numerator*pow(x.denominator%P,P-2,P))%P
leadm=[modp(l) for l in lead]
tau=Fraction(-1,2)
rowsv=[[fS(l,kp) for kx,kp in pts] for l in range(2,R_)]+[[fx(l,kx)+l*tau**(l-1) for kx,kp in pts] for l in range(3,R_)]
labs=[f"(v, S'_{l-1}) level {l+1}" for l in range(2,R_)]+[f"(y_{l}, vslash T) level {l+1}" for l in range(3,R_)]
print("free-coordinate rows: model multiplicity",n-rank(rowsv+[ell]),"| module",len(ker))
allzero=True
for lab,row in zip(labs,rowsv):
    val=sum(x*lm*modp(f) for x,lm,f in zip(am,leadm,row))%P; allzero&=(val==0)
    print("  ",lab,":",val)
val=sum(x*lm*modp(f) for x,lm,f in zip(am,leadm,ell))%P; allzero&=(val==0)
print("   Gamma_{3,2} via ell :",val)
print("module invariant killed by every free-coordinate row:",allzero)
print("old rows (slice coordinate x_1), for comparison:")
labs=[f"(lead_x, S'_{l-1}) level {l+1}" for l in range(2,R_)]+[f"(y_{l}, lead_S) level {l+1}" for l in range(3,R_)]
for lab,row in zip(labs,rows):
    print("  ",lab,":",sum(x*lm*modp(f) for x,lm,f in zip(am,leadm,row))%P)
pass
