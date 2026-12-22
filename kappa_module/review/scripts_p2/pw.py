"""Pointwise: every kernel vector of the module (singlet and 28 blocks) against my exact rows, mixing included.  One normalisation constant
(SS/xx) per type, fitted in ONE block and then held fixed.  28: rows (v,y), first-structure (vT)S, and Gamma_{2,2} with constant mu fitted likewise."""
import os,sys
os.environ["KAPPA_PRIME"]="1048571"
import kappa_module as km
from fractions import Fraction as Q
from myrows import ux,mx,wS,f1,f2,g1,gb,LAM
P=km.P; C=777
md=lambda x:(Q(x).numerator*pow(Q(x).denominator%P,P-2,P))%P
F0=lambda k:gb(-k,k-1); G0=lambda k:-Q(1,2)*gb(Q(-1,2),k)*4**k   # leads: xhat_k: [t^k]t(1+t)^-k ; Shat_k: -t/(1+2t)
def kernel(lam,N2,D2):
    B=km.monos(D2,2,lam); Rw=[]
    for q in range(4): o=km.raise_ops(q); Rw+=km.build(B,[km.apply(m,*o) for m in B])
    p=(N2-lam[0])//2+1; dy,de=km.F_ops(C,p>1); pl=[{m:1} for m in B]
    if p==1: pl=[km.apply(m,dy,de) for m in B]
    else:
      for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
    piv={}
    for rw in Rw+km.build(B,pl):
        rw={k:v%P for k,v in rw.items() if v%P}
        while rw:
            c=min(rw)
            if c not in piv: iv=pow(rw[c],P-2,P); piv[c]={k:v*iv%P for k,v in rw.items()}; break
            t=rw[c]
            for k,v in piv[c].items():
                x=(rw.get(k,0)-t*v)%P
                if x: rw[k]=x
                else: rw.pop(k,None)
    free=[c for c in range(len(B)) if c not in piv]; out=[]
    for fr in free:
        v=[0]*len(B); v[fr]=1
        for c in sorted(piv,reverse=True): v[c]=-sum(x*v[k] for k,x in piv[c].items() if k!=c)%P
        out.append(v)
    return B,out
def singlet(N2,D2,c0):
    D=D2//2;R=D-N2//2-1; B,ker=kernel(LAM['1'],N2,D2)
    mu=km.vec(0,1);mm=km.vec(0,-1);s0=km.KETS[0];ms=km.neg(s0); res=[]
    for v in ker:
        a={};b={}
        for c,(ys,es) in enumerate(B):
            if len(ys)==2 and {ys[0][2],ys[1][2]}=={mu,mm}:
                kp=[y[1] for y in ys if y[2]==mu][0]; a[kp]=v[c]           # coefficient of x_kp^{mu} x_{D-kp}^{mm}
            if len(es)==2 and {es[0][2],es[1][2]}=={s0,ms}:
                i=0 if es[0][2]==s0 else 1; b[es[i][1]]=v[c]*(1 if i==0 else -1)%P
        A={k:a.get(k,0)*md(F0(k)*F0(D-k))%P for k in range(2,D-1)}         # times leads; ordered sum over k
        Bb={k:b.get(k,0)*md(G0(k)*G0(D-1-k))%P for k in range(1,D-1)}
        sy=all(A[k]==A[D-k] for k in A) and all((Bb[k]+Bb[D-1-k])%P==0 for k in Bb)
        y=[sum(A[k]*md(ux(m,k)) for k in A)%P for m in range(3,R)]
        S=[(sum(A[k]*md(2*l*mx(l+1,k)) for k in A), sum(Bb[k]*md(wS(l,D-k)-wS(l,k+1)) for k in Bb)) for l in range(1,R-1)]
        T4=(sum(A[k]*md(f1(k)*f1(D-k)-f2(k)-f2(D-k)) for k in A), sum(Bb[k]*md(g1(k+1)-g1(D-k)) for k in Bb))
        res.append((sy,y,S,T4))
    return res
if __name__=="__main__":
    c0=None
    for N2,h in ((6,1),(6,2),(6,3),(6,4),(8,1),(8,2),(8,3),(8,4),(4,1),(4,3),(2,2),(0,4)):
        D2=2*N2+2*h; r=singlet(N2,D2,c0)
        for i,(sy,y,S,T4) in enumerate(r):
            rowsS=S+[T4]
            if c0 is None:
                q=next((x for x in rowsS if x[1]%P),None); c0=-q[0]*pow(q[1]%P,P-2,P)%P; print("SS/xx constant fitted once:",c0,"= +-1/c:",c0*C%P in(1,P-1),"= +-c:",c0 in (C,P-C))
            print(f"singlet N={N2/2:g} h={h} vec {i}: symmetry {sy}; y rows zero {all(x==0 for x in y)} ({len(y)}); (vT)S_l rows with mixing zero {all((p+c0*q)%P==0 for p,q in S)} ({len(S)}); T^4 row zero {(T4[0]+c0*T4[1])%P==0} (xx part alone {T4[0]%P==0}); mixing needed: {any(p%P for p,q in S)}",flush=True)
