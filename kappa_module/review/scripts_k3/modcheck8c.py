"""Pointwise test: does the module's kernel (kappa_module, mod p) annihilate the exact rows of rows8c.py?
Also: which of the author's model rows does it annihilate?  Usage: modcheck8c.py N2 dd   (D2 = 2*N2 + dd)"""
import sys, os
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
import kappa_module as km
from rows8c import rows, cx, LS, Lx
from fractions import Fraction as Q
P=km.P
def nullspace(rows_,n):
    piv={}
    for r in rows_:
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
    for c in sorted(piv,reverse=True):
        for c2 in list(piv):
            if c2!=c and c in piv[c2]:
                f=piv[c2][c]
                for k,v in piv[c].items(): piv[c2][k]=(piv[c2].get(k,0)-f*v)%P
                piv[c2]={k:v for k,v in piv[c2].items() if v}
    free=[c for c in range(n) if c not in piv]; out=[]
    for f in free:
        v=[0]*n; v[f]=1
        for c,r in piv.items(): v[c]=(-r.get(f,0))%P
        out.append(v)
    return out
md=lambda x:(x.numerator*pow(x.denominator%P,P-2,P))%P
N2=int(sys.argv[1]); D2=2*N2+int(sys.argv[2]); lam=(1,1,1,-1)
B=km.monos(D2,2,lam); R=[]
for k in range(4): o=km.raise_ops(k); R+=km.build(B,[km.apply(m,*o) for m in B])
p=(N2-lam[0])//2+1; dy,de=km.F_ops(777,p>1); pl=[{m:1} for m in B]
for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
ker=nullspace(R+km.build(B,pl),len(B))
pts,Rw=rows(N2,D2)
print(f"N={N2/2} D={D2/2} D-2N={(D2-2*N2)/2}: monomials {len(B)}, module kernel dim {len(ker)}, points {len(pts)}")
# read a(kx,kS) on each monomial type; check all types give proportional vectors
for vi,v in enumerate(ker):
    typ={}
    for c,m in enumerate(B):
        ys,es=m; typ.setdefault((ys[0][2],es[0][2]),{})[(ys[0][1],es[0][1])]=v[c]
    vecs=[[t.get(pt,0) for pt in pts] for t in typ.values()]
    def prop(a,b):
        return all((a[i]*b[j]-a[j]*b[i])%P==0 for i in range(len(a)) for j in range(len(a)))
    nz=[w for w in vecs if any(w)]
    print(f" kernel vector {vi}: {len(typ)} monomial types, {len(nz)} nonzero, all proportional: {all(prop(nz[0],w) for w in nz)}")
    a=nz[0]
    for key,row in Rw.items():
        val=sum(x*md(y) for x,y in zip(a,row))%P
        print("   ",key,"->", "0" if val==0 else "NONZERO")
