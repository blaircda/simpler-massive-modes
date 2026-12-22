"""Module H (kappa_module.block, mod p) against the refined pole formula in the classes with p>=3 variables that enter nu<=4, beyond n=12:
N=1/2, p=3 ; N=1, p=3 ; N=0, p=4.  (p<=2 is PROOF_P2.md; N=0, p=3 has no dominant singlet of the right parity.)  Reads no data.
A zero mod a prime is rigorous (the kernel can only be too large mod p).
Usage: nu4_module_check.py out.txt N2 p nmin nmax seconds"""
import sys,time
OUT,N2,p,n0,n1,TB=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6])
sys.argv=['x','6','40']
import sym_match as sm
from pole_sum_core import irreps
import kappa_module as km
T={k:sm.term(k,2*n1-2-N2,p) for k in range(1,p+2)}
def formula(lam,D2):
    t=0
    for k in T:
        d=D2-(k-1)*(N2+2)-2*(k//2)
        if d>=0:
            x=T[k][d].get(p-k+1); t+=(-1)**(k-1)*(irreps(x).get(lam,0) if x else 0)
    return t
L={0:[(0,0,0,0)],1:[(1,1,1,1),(1,1,1,-1)],2:[(0,0,0,0),(2,0,0,0),(2,2,0,0),(2,2,2,0),(2,2,2,2),(2,2,2,-2)]}[N2]
t0=time.time(); fh=open(OUT,'w'); tot=bad=sk=0; nz=[]
for n in range(n0,n1+1):
    for lam in L:
        D2=2*n-2-N2
        if time.time()-t0>TB: sk+=1; continue
        m=km.block((lam,N2,D2,p,777))[3]; w=formula(lam,D2); tot+=1; bad+=(m!=w)
        if m or w: nz.append((n,lam,m,w))
s=f"N={N2/2:g} p={p} nu={N2/2+p:g}, n={n0}..{n1}, all dominant lam: classes {tot}, non-zero (n, lam doubled, module, formula) {nz}, mismatches {bad}, skipped for time {sk}"
print(s,file=fh); print(s,flush=True)
