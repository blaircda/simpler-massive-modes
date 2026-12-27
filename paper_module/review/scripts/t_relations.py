"""Prop. 4.4: number of linear relations among the listed functions, sector by sector, by exact rank over Q (mod 2^31-1).  R=3..14, all h>=1 with K>=4.
Lemma 4.3: the ratios f1/f0, f2/f0, g1/g0 by power series.  Also Sigma_0-Sigma_inf at h=7/2 and the identity g_x+g_S."""
from fractions import Fraction as Fr
from t_slots_rank import rank
P=(1<<31)-1
f=lambda x:x.numerator*pow(x.denominator,P-2,P)%P
e=lambda p,k:Fr(1)/(Fr(k)-p-Fr(1,2)); dl=lambda j,k:Fr(int(j==k))
bad=[]; cnt=0
for R in range(3,15):
    U={'x':[(e,p) for p in range(1,(R-2)//2+1)]+[(dl,j) for j in range(2,(R-1)//2+1)],'S':[(e,p) for p in range(1,(R-1)//2+1)]+[(dl,j) for j in range(2,R//2+1)]}
    for typ in ('xx','SS','xS'):
        for K in range(4,2*R+3):
            h=Fr(2*R+2)-K if typ=='xx' else Fr(2*R+3)-K if typ=='SS' else Fr(2*R)+Fr(5,2)-K
            if h<1: continue
            ks=list(range(2,K-1))
            def go(name,rows,want):
                global cnt
                cnt+=1; n=len(rows)-rank([[f(x) for x in r] for r in rows]) if rows else 0
                if n!=want: bad.append((name,"R",R,"h",str(h),"found",n,"table",want))
            fl=lambda x:max(0,x.numerator//x.denominator)
            if typ!='xS':
                u=U['x' if typ=='xx' else 'S']; pts=[k for k in ks if 2*k<=K]
                sy=[[g(a,k)+g(a,K-k) for k in pts] for g,a in u]; an=[[g(a,k)-g(a,K-k) for k in pts] for g,a in u]; c=[[Fr(1)]*len(pts)]; li=[[Fr(2*k-K) for k in pts]]
                if typ=='xx': go('xx 1',sy,fl((h-5)/2)); go('xx 28',an,fl((h-4)/2)); go('xx 35v',c+sy,fl((h-3)/2))
                else: go('SS 1',an+li,fl((h-1)/2)); go('SS 28',c+sy,fl((h-2)/2)); go('SS 35s',an,fl((h-3)/2))
            else:
                ux=[[g(a,k) for k in ks] for g,a in U['x']]; us=[[g(a,K-k) for k in ks] for g,a in U['S']]
                go('xS 56',[[Fr(1)]*len(ks)]+ux+us,fl(h-Fr(7,2)))
                go('xS 8c',[[Fr(-3*(k-1)+(K-k-2)) for k in ks]]+ux+us,1 if h==Fr(7,2) else fl(h-Fr(7,2)))
print("sector cases",cnt,"mismatches",len(bad),bad[:6])
# g_x+g_S
ok=True
for R in range(3,40):
    for h in (3,4):
        D=2*R+2-h; K=D+1; N=Fr(D-h,2)
        Jx,Px,Js,Ps=(R-1)//2,(R-2)//2,R//2,(R-1)//2
        gx=sum((Fr(D,2)-i)**2 for i in range(Jx+1,D) if 2*i<D)-sum((Fr(D,2)-p-Fr(1,2))**2 for p in range(1,Px+1))
        gs=sum((Fr(K,2)-p-Fr(1,2))**2 for p in range(1,Ps+1))-sum((Fr(K,2)-i)**2 for i in range(Js+1,K) if 2*i<K)
        ok&=gx+gs==Fr((D-1)*(D-2),8)
print("g_x+g_S=(D-1)(D-2)/8, R<40:",ok)
# Lemma 4.3: series in s, t(1+t)=s, omega=1+2t
T=26
def smul(a,b): 
    o=[Fr(0)]*T
    for i,x in enumerate(a):
        if x:
            for j in range(T-i): o[i+j]+=x*b[j]
    return o
def inv(a):
    o=[Fr(0)]*T; o[0]=1/a[0]
    for n in range(1,T): o[n]=-sum(a[i]*o[n-i] for i in range(1,n+1))/a[0]
    return o
t=[Fr(0)]*T
for _ in range(T): q=smul(t,t); t=[Fr(int(i==1))-q[i] for i in range(T)]
om=[Fr(int(i==0))+2*t[i] for i in range(T)]; io=inv(om); t1=[Fr(int(i==0))+t[i] for i in range(T)]
pw=lambda a,n:[Fr(int(i==0)) for i in range(T)] if n==0 else smul(a,pw(a,n-1)); X=lambda g:smul(smul(t1,io),g)
f0=t; f1=[-x for x in smul(smul(pw(t,2),t1),pw(io,2))]; f2=[x/2 for x in smul(smul(pw(t,3),pw(t1,2)),pw(io,4))]
g0=[-x for x in smul(t,io)]; g1=[x/6 for x in smul(smul(pw(t,2),[3*int(i==0)+4*t[i] for i in range(T)]),pw(io,3))]
r=all(X(f1)[k]/X(f0)[k]==Fr(k-1,2) and X(f2)[k]/X(f0)[k]==Fr((k-1)*(k-2),24) for k in range(2,T)); r2=all(g1[k-1]/g0[k-1]==Fr(k-2,6) for k in range(2,T))
print("Lemma 4.3 ratios, k<26:",r,r2)
