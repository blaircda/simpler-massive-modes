"""Fixed number p=nu-N of transverse variables: pole sum (own code) against the module (own code), all dominant (N;lam), D=n-1-N up to 2N+hmax.
usage: t_p.py p N2min N2max hmax [part/parts]"""
import sys,time
from excess import *
import mymodule as mm
p=int(sys.argv[1]); a,b=int(sys.argv[2]),int(sys.argv[3]); hm=int(sys.argv[4]); t=time.time()
E2m=2*(b+hm)
def fk(k,E2):
    if k==1: return fibre(E2,p)
    F=Fock(E2,p)
    for j in range(2,E2//2+3):
        if j!=k: F.boson(2*(j-1),VEC)
    m=1
    while 2*m<k: F.fermion(k-2*m,C8,0); m+=1
    i=1
    while k+2*i-2<=E2: F.fermion(k+2*i-2,S8,1); i+=1
    for j in range(3,k+1): F.poly([(0,0,1),(2,2*(j-2),-1)])
    for j in range(1,k): F.geom(2*j)
    if k%2==0:
        G=[defaultdict(int) for _ in range(E2+1)]
        for d in range(E2+1):
            for (q,x),c in F.F[d].items():
                for w in VEC+S8: G[d][(q,addw(x,w))]+=c
        F.F=G
    return F
A=defaultdict(int); kk=defaultdict(set)              # A[(N2,lam,E2)]
for k in range(1,p+2):
    F=fk(k,E2m)
    for e in range(E2m+1):
        for q,f in split(F.F[e]).items():
            aa=p-(k-1)-q
            if aa<0: continue
            if k==1 and aa: continue
            for x,c in f.items():
                if not c: continue
                sg,lam=reflect((2*aa+x[0],x[1],x[2],x[3])) if k>1 else (None,None)
                if k==1: continue
                if not sg: continue
                for N2 in range(a,b+1):
                    if N2<lam[0] or (N2-lam[0])%2: continue
                    ex=e+2*(k//2)+(k-1)*N2
                    if ex<=E2m: A[(N2,lam,ex)]+=(-1)**(k-1)*sg*c; kk[(N2,lam,ex)].add(k)
            if k==1 and q==p:
                for lam,c in irreps(f).items():
                    for N2 in range(a,b+1):
                        if N2>=lam[0] and (N2-lam[0])%2==0: A[(N2,lam,e)]+=c; kk[(N2,lam,e)].add(1)
print("poles %.0fs"%(time.time()-t),flush=True)
i,j=map(int,sys.argv[5].split('/')) if len(sys.argv)>5 else (0,1)
cnt=nz=0; bad=[]; k3=0; last=defaultdict(int); mx=defaultdict(int)
J=sorted(k for k in A if k[2]+2*p<=2*k[0]+2*hm)
for N2,lam,e in J[i::j]:
    D2=e+2*p; m,c=mm.mult(N2,lam,D2,p); w=A[(N2,lam,e)]; cnt+=1; nz+=m!=0; k3+=max(kk[(N2,lam,e)])>=3
    if m: mx[N2]=max(mx[N2],D2-2*N2)
    if m!=w: bad.append((N2,lam,"D2",D2,m,w))
print(f"p={p} 2N={a}..{b} h<={hm}: classes {cnt}, non-zero {nz}, with a k>=3 term {k3}, mismatches {len(bad)} {bad[:5]}; largest 2h with a non-zero multiplicity per 2N: {dict(mx)}; {time.time()-t:.0f}s")
