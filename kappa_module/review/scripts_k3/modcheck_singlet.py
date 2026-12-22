"""Singlet two-variable block: does the module kernel annihilate the exact theta^0 rows (xx part) in v coordinates?
Rows (ordered points k1+k2=D): ('vy',m): Lx(k1)Ym(k2) [K-row, v.y_m], ('vy_model',m): Lx(k1)*cx(m,k2)/m [author's x_1 coordinates],
('yy',m,m2): Ym(k1)Ym2(k2) [non-K], ('ll'): Lx(k1)Lx(k2) [v.v=0, not a row].  Usage: modcheck_singlet.py N2 dd"""
import sys
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
import kappa_module as km
from rows8c import cx, Lx, Ym, rank
from modcheck8c import nullspace, md
P=km.P
N2=int(sys.argv[1]); D2=2*N2+int(sys.argv[2]); lam=(0,0,0,0); D=D2//2; R=(D2-N2-2)//2
B=km.monos(D2,2,lam); Rr=[]
for k in range(4): o=km.raise_ops(k); Rr+=km.build(B,[km.apply(m,*o) for m in B])
p=(N2-lam[0])//2+1; dy,de=km.F_ops(777,p>1); pl=[{m:1} for m in B]
for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
ker=nullspace(Rr+km.build(B,pl),len(B))
pts=[(a,D-a) for a in range(2,D-1)]
rows={}
for m in range(3,R):
    if m+1<=R: rows[('vy',m)]=[Lx(a)*Ym(m,b) for a,b in pts]; rows[('vy_model',m)]=[Lx(a)*cx(m,b)/m for a,b in pts]
    for m2 in range(m,R):
        if m+m2<=R: rows[('yy',m,m2)]=[Ym(m,a)*Ym(m2,b) for a,b in pts]
rows[('ll',)]=[Lx(a)*Lx(b) for a,b in pts]
print(f"singlet N={N2/2} D={D} D-2N={(D2-2*N2)/2}: monomials {len(B)}, kernel {len(ker)}, xx points {len(pts)}, R={R}")
mu=(2,0,0,0)
for vi,v in enumerate(ker):
    a={}
    for c,mn in enumerate(B):
        ys,es=mn
        if len(ys)==2 and ys[0][2]==mu and ys[1][2]==tuple(-x for x in mu): a[(ys[0][1],ys[1][1])]=v[c]
        if len(ys)==2 and ys[1][2]==mu and ys[0][2]==tuple(-x for x in mu): a[(ys[1][1],ys[0][1])]=v[c]
    av=[a.get(pt,0) for pt in pts]
    sym=all(a.get((x,y),0)==a.get((y,x),0) for x,y in pts)
    print(f" kernel vector {vi}: xx part nonzero {any(av)}, symmetric {sym}")
    for key,row in rows.items():
        val=sum(x*md(y) for x,y in zip(av,row))%P
        print("   ",key,"->","0" if val==0 else "NONZERO")
# corrected xx-singlet sector rank (symmetric functions) vs author's model
sym=lambda F:[F[i]+F[len(pts)-1-i] for i in range(len(pts))]
Kc=[sym(r) for k,r in rows.items() if k[0]=='vy']; Km=[sym(r) for k,r in rows.items() if k[0]=='vy_model']
dimsym=(len(pts)+1)//2
print(f" xx singlet: dim sym functions {dimsym}; rank corrected K-rows {rank(Kc) if Kc else 0}, rank author model rows {rank(Km) if Km else 0}")
