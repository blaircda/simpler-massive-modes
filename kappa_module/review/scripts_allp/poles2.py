"""(a) full refined pole formula at lam=(p,0,0,0), nu=N+p against the closed form; (b) non-dominant (N;lam) entries the script drops; (c) last non-zero D."""
import sys,time
from collections import defaultdict
NU2=int(sys.argv[1]); NM=int(sys.argv[2]); sys.argv=['x',str(NU2),str(NM)]
import sym_match as sm
from modA import gb
t=time.time(); G=sm.G; out=defaultdict(int)
for k in range(1,sm.PM+2):
    e=2*(k//2); g=G-e-2*(k-1)
    if g<0: break
    for d,f in enumerate(sm.term(k,g,sm.PM-k+1)):
        for p,h in f.items():
            for l,v in sm.irreps(h).items():
                for N2 in range(0,G+1):
                    D=d+e+N2+(k-1)*(N2+2)
                    if D>G or N2+2*(p+k-1)>NU2: break
                    out[(N2,l,p+k-1,D)]+=(-1)**(k-1)*v
bad=cnt=0
for p in range(1,NU2//2+1):
    for N in range(p,NU2//2-p+1):
        top=G//2-N; w=[0]*p+[x-y for x,y in zip(gb(N+p,p,top),gb(N+p,p-1,top))]; cnt+=1
        for D in range(0,top+1): bad+=(out.get((2*N,(2*p,0,0,0),p,2*(N+D)),0)!=w[D])
print(f"nu<={NU2/2} n<={NM}: (p,N) pairs {cnt}, coefficients wrong {bad}")
nd=[(a,v) for a,v in out.items() if v and (a[1][0]>a[0] or (a[1][0]-a[0])%2)]
par=[x for x in nd if (x[0][1][0]-x[0][0])%2==0]
print("non-dominant nonzero entries",len(nd),"of these right parity (lam1>N)",len(par),"negative",sum(v<0 for _,v in par),sorted(par)[:3],"min",min(v for _,v in par))
print(f"{time.time()-t:.0f}s")
