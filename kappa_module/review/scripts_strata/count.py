"""cheap falsifier: assume H^0=A and H^1..H^6=0 for nu>0. Then ranks r_i are determined by c_i and A and must be >=0 (i<=6), and r_6<=c_7, H7-H8 = A-chi1 >= -c_8."""
import sys,time
from st import *
Q=int(sys.argv[1]); P={}; t0=time.time()
for k in range(1,2*Q+2):
    g=2*Q-2*(k-1+k//2)
    if g<0: break
    P[k]=run("pole",k,g,Q)
F=run("strata",1,2*Q-1); bad=0; tot=0; viol=[]; h8=[]; r6tight=0; h7=0
for E2 in range(0,2*Q):
    for nu2 in range(1,2*Q-E2+1):
        if (E2+nu2)%2: continue
        C=defaultdict(lambda:[0]*9)
        for v,l,m in F.get(E2,[]):
            N2=nu2-2*v
            if (N2-l[0])%2: continue
            r=bott(N2,l)
            if not r: continue
            x=N2+8; f=[l[0]+6,l[1]+4,l[2]+2,l[3]]; n=sum(abs(y)>abs(x) for y in f); C[r[1]][n if x>=0 else 8-n]+=m
        A=clean(pole(P,E2+nu2,nu2))
        for L in set(C)|set(A):
            c=C[L]; a=A.get(L,0); tot+=1; r=[0]*7; r[0]=c[0]-a
            for i in range(1,7): r[i]=c[i]-r[i-1]
            d=a-sum((-1)**i*y for i,y in enumerate(c))      # H7-H8
            ok=all(x>=0 for x in r) and r[6]<=c[7] and -d<=c[8] and a>=0
            h7+=d>0
            if d<0: h8.append((E2/2,nu2/2,tuple(x/2 for x in L),d,c[7],c[8]))
            if not ok: bad+=1; viol.append((E2/2,nu2/2,L,c,a,r,d))
print("n<=",Q+1,"nu>0: cells",tot,"violations",bad,viol[:3]); print("cells with A-chi1>0:",h7,"; <0 (H^8 forced non-zero):",len(h8),h8[:6],round(time.time()-t0))
