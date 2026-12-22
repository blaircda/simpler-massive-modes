from fractions import Fraction as Q
from myrows import ux,mx,wS,f1,f2,g1,rank,system
from math import prod
ok={k:True for k in("y","alpha","gx","mix","solv","id","relG","G_only_on_I")}
for N in range(0,15):
    for h in (3,4):
        D=2*N+h; R=D-N-1; K=D+1; Px,Jx,PS,JS=(R-2)//2,(R-1)//2,(R-1)//2,R//2
        if R<3: continue
        I=range(Jx+1,D-Jx); a={k:Q(0) for k in range(2,D-1)}; x=lambda k:k-Q(D,2)
        for k in I:
            a[k]=(x(k) if h==3 else 1)*prod(((k-p-Q(1,2))*(D-k-p-Q(1,2)) for p in range(1,Px+1)),start=Q(1))/prod((k-i for i in I if i!=k),start=1)
        ok["y"]&=all(sum(a[k]*(ux(m,k)+ux(m,D-k)) for k in a)==0 for m in range(3,R))
        al=sum(a.values()); ok["alpha"]&=al==(-1)**Px
        gx=sum((Q(D,2)-i)**2 for i in range(Jx+1,D) if 2*i<D)-sum((Q(D,2)-p-Q(1,2))**2 for p in range(1,Px+1))
        ok["gx"]&=sum(a[k]*x(k)**2 for k in a)==al*gx
        ok["mix"]&=all(sum(a[k]*l*mx(l+1,k) for k in a)==al*l*Q(-1,2)**l for l in range(1,R-1))
        # solve for b
        pts=[k for k in range(2,K-1) if 2*k<K]
        rows=[[wS(l,k)-wS(l,K-k) for k in pts]+[al*l*Q(-1,2)**l] for l in range(1,R-1)]
        rows.append([2*(g1(k)-g1(K-k)) for k in pts]+[-sum(a[k]*(f1(k)*f1(D-k)-f2(k)-f2(D-k)) for k in a)])
        # rows: sum_un b(w(k)-w(K-k)) = rhs ; T4: sum_ordered b(g1(k)-g1(K-k)) = 2 sum_un
        ok["solv"]&=rank([r[:-1] for r in rows])==rank(rows)
        gS=sum((Q(K,2)-p-Q(1,2))**2 for p in range(1,PS+1))-sum((Q(K,2)-i)**2 for i in range(JS+1,K) if 2*i<K)
        ok["id"]&=gx+gS==Q((D-1)*(D-2),8)
        G=lambda k:(k-Q(K,2))*prod(((k-Q(K,2))**2-(Q(K,2)-i)**2 for i in range(JS+1,K) if 2*i<K),start=Q(1))/prod(((k-Q(K,2))**2-(Q(K,2)-p-Q(1,2))**2 for p in range(1,PS+1)),start=Q(1))
        ok["G_only_on_I"]&=all((G(k)==0)==(JS<k<K-JS) for k in range(2,K-1))
print(ok)
