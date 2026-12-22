"""Exact theta^1 rows (+ Gamma_{3,2}) of rho on the two-slot 8c sector, in free coordinates on the stratum:
x_perp(t) = v t + sum_m y_m (t^m - tau^{m-1} t), v null, tau=-phi/z (so x_perp(tau)^2=0), u=z/(2phi)=1 => tau=-1/2.
x slot (weight one):  xhat_k = [t^k] x(t) (1+t)^{-k}
S slot (weight zero): Shat_k = [t^k] S_tot(t) (1+2t)(1+t)^{-k-1},  S_tot = S(t) - xslash_perp(t) T/(phi+z t),  S_{m-1}=S'_{m-1}+yslash_m T/z
(conventions of review/scripts/flow.py, which was checked for residual-kappa invariance)."""
from fractions import Fraction as Q
from math import comb
import sys
def gb(n,k):            # generalized binomial C(n,k), k>=0 integer
    if k<0: return Q(0)
    r=Q(1)
    for i in range(k): r=r*(n-i)/(i+1)
    return r
tau=Q(-1,2)
def cx(m,k):            # [t^k] t^m (1+t)^{-k}
    return gb(-k,k-m)
def cs(j,k):            # [t^k] t^j (1+2t)(1+t)^{-k-1}
    return gb(-k-1,k-j)+2*gb(-k-1,k-j-1)
Lx=lambda k: cx(1,k)
Ym=lambda m,k: cx(m,k)-tau**(m-1)*cx(1,k)
Sl=lambda l,k: cs(l,k)
# lead of S slot: -(vslash T) t/(phi+zt) = -(vslash T/z) * t/(t-tau)... with u=1: 1/phi=2/z, t/(phi+zt)=(2/z) t/(1+2t)
LS=lambda k: -2*(gb(-k-1,k-1))          # [t^k] t/(1+2t) * (1+2t)(1+t)^{-k-1} = [t^k] t (1+t)^{-k-1}
# leftover yslash_m T/z: t^{m-1} - t(t^{m-1}-tau^{m-1})/(t-tau) = -sum_{j=1}^{m-2} t^j tau^{m-1-j}
LO=lambda m,k: -sum(tau**(m-1-j)*cs(j,k) for j in range(1,m-1))
def rank(rows):
    A=[r[:] for r in rows if any(r)]; r=0
    if not A: return 0
    for c in range(len(A[0])):
        p=next((i for i in range(r,len(A)) if A[i][c]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for i in range(r+1,len(A)):
            if A[i][c]: f=A[i][c]/A[r][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        r+=1
    return r
def rows(N2,D2,lev=None):
    K=(D2+1)//2; R=(D2-N2-2)//2
    pts=[(kx,K-kx-1) for kx in range(2,K-1)]          # (k_x, k_S), k'=k_S+1
    ell=lambda kx,kS: Q(-3*(kx-1)+(kS+1-2))
    Rw={}
    for l in range(1,R):
        if l+2<=R: Rw[('vS',l)]=[Lx(a)*Sl(l,b) for a,b in pts]
    for m in range(3,R):
        if m+1<=R:
            Rw[('A',m)]=[Ym(m,a)*LS(b) for a,b in pts]
            Rw[('B',m)]=[Lx(a)*LO(m,b) for a,b in pts]
            Rw[('Amodel',m)]=[(cx(m,a)/m)*LS(b) for a,b in pts]   # no tau-shift (x_1 coordinates)
    for m in range(3,R):
        for l in range(1,R):
            if m+l+1<=R: Rw[('yS',m,l)]=[Ym(m,a)*Sl(l,b) for a,b in pts]
        for m2 in range(3,R):
            if m+m2<=R and m2>=m: Rw[('yyT',m,m2)]=[Ym(m,a)*LO(m2,b)+(Ym(m2,a)*LO(m,b) if m2!=m else 0) for a,b in pts]
    Rw[('G32',)]=[Lx(a)*LS(b)*ell(a,b) for a,b in pts]
    Rw[('lead-lead',)]=[Lx(a)*LS(b) for a,b in pts]
    return pts,Rw
if __name__=="__main__":
    for N2 in (7,9):
        for dd in (3,5,7,9):
            D2=2*N2+dd; pts,Rw=rows(N2,D2)
            K=[k for k in Rw if k[0] in ('vS','A','G32')]
            Kmodel=[k for k in Rw if k[0] in ('vS','Amodel','G32')]
            th1=[k for k in Rw if k[0] in ('vS','A','B','yS','yyT')]
            r=lambda ks: rank([Rw[k] for k in ks])
            print(f"N={N2/2} D-2N={dd/2} points={len(pts)} | model rows (x_1 coords) rank {r(Kmodel)}/{len(Kmodel)}"
                  f" | K rows in v coords rank {r(K)}/{len(K)} | all theta^1 rows rank {r(th1)}/{len(th1)}"
                  f" | theta^1 + G32 rank {r(th1+[('G32',)])} | theta^1 + lead-lead {r(th1+[('lead-lead',)])}")
