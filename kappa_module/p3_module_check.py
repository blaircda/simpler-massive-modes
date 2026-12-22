"""Three-variable part (nu-degree N+3): module kappa_module.block (mod p) against the refined pole formula.  Reads no data.
Usage: p3_module_check.py out.txt N2 nmin nmax seconds   (every dominant (N;lam) that can occur at p=3; stops starting new blocks after the time budget and says what was skipped)"""
import sys,time
OUT,N2,n0,n1,TB=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])
sys.argv=['x','6','40']
import sym_match as sm
from pole_sum_core import V,S8,mul,irreps
import kappa_module as km
G=2*n1-2; g0=G-N2
T={k:sm.term(k,g0,3) for k in (1,2,3,4)}
IR={}
def formula(lam,D2):
    t=0
    for k in (1,2,3,4):
        d=D2-(k-1)*(N2+2)-2*(k//2)
        if d<0: continue
        if (k,d) not in IR: x=T[k][d].get(4-k); IR[k,d]=irreps(x) if x else {}
        t+=(-1)**(k-1)*IR[k,d].get(lam,0)
    return t
# weights that occur in products of three variables
L=set()
for b in range(4):
    f={(0,0,0,0):1}
    for i in range(3): f=mul(f,{w:1 for w in (V if i<b else S8)})
    L|=set(irreps(f))
L=sorted(l for l in L if l[0]<=N2 and (l[0]+N2)%2==0)
t0=time.time(); tot=bad=nz=sk=0; fh=open(OUT,'w')
def say(*x): print(*x,file=fh,flush=True); print(*x,flush=True)
for n in range(n0,n1+1):
    D2=2*n-2-N2; row=[]
    for lam in L:
        w=formula(lam,D2)
        if time.time()-t0>TB: sk+=1; continue
        r=km.block((lam,N2,D2,3,777)); tot+=1; nz+=(r[3]!=0); bad+=(r[3]!=w); row.append((lam,r[3],w))
    say(f"N={N2/2:g} n={n} D-2N={(D2-2*N2)/2:g}: (lam doubled, module, formula)",row)
say(f"N={N2/2:g} p=3 classes {tot} nonzero {nz} mismatches {bad} skipped for time {sk}")
