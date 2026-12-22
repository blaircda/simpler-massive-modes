"""Module (kappa_module.block, mod p) vs refined formula per nu-sector, N>=3, far beyond n<=3N+3 (k=4 term present).
Checks mult >= [k=1]-[k=2] (K3.md §2) and mult = full formula (Conjecture K_nu)."""
import sys,io,contextlib
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
from multiprocessing import Pool
from kappa_module import block
sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
G=34; F={k:r.term(k,G) for k in range(1,5)}
def formula(lam,N2,D2,p0):
    parts=[]
    for k in range(1,5):
        d=D2-(k-1)*(N2+2)-2*(k//2); v=0
        if d>=0:
            h=F[k][d].get(p0-(k-1))
            if h: v=r.irreps(h).get(lam,0)
        parts.append(v)
    return parts
J=[]
for D2 in (26,28,30,32):
    J+=[((2,0,0,0),6,D2,1,777),((0,0,0,0),6,D2,2,777),((2,2,0,0),6,D2,2,777),((4,0,0,0),6,D2,2,777),((2,2,2,2),6,D2,2,777)]
for D2 in (27,29,31):
    J+=[((1,1,1,1),7,D2,1,777),((1,1,1,-1),7,D2,2,777),((3,1,1,-1),7,D2,2,777)]
J+=[((2,0,0,0),6,22,3,777),((2,0,0,0),6,24,3,777),((0,0,0,0),8,30,2,777),((2,2,0,0),8,30,2,777)]
def job(a): return a,block(a)[3]
if __name__=="__main__":
    with Pool(3) as P: res=P.map(job,J)
    print("lam | N | D | n | p0 | module | (k1,k2,k3,k4) | formula | mult>=k1-k2")
    for (lam,N2,D2,p0,_),m in res:
        pr=formula(lam,N2,D2,p0); f=pr[0]-pr[1]+pr[2]-pr[3]
        print(lam,N2/2,D2/2,(D2+N2)//2+1,p0,m,tuple(pr),f,m>=pr[0]-pr[1],"" if m==f else "<-- MISMATCH",flush=True)
