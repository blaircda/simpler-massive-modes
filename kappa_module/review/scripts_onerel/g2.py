"""referee (bonus): the SAME seven symmetries with psi_45=0 at g>=2, dimension of the kernel against T_g (torus weights).  usage g2.py maxsec w1..w5"""
import sys,time
from reduced import ker
from model import RPAR
from poles import Ttor,setQ
TB=float(sys.argv[1]); w=tuple(map(int,sys.argv[2:7])); setQ(30); F={i//2:int(c) for i,c in enumerate(Ttor(w)) if c}; t0=time.time(); row=[]; last=0
for lev in range(max(1,min(F)-1),max(F)+2):
    if time.time()-t0+4*last>TB: break
    t1=time.time(); b,K=ker(w,lev,RPAR); row.append((lev,len(b),len(K),F.get(lev,0))); last=time.time()-t1; print(row[-1],f"{time.time()-t0:.0f}s",flush=True)
print("w",tuple(x/2 for x in w),"g",(w[3]+w[4])/2,"(level, dim, kernel of seven symmetries, T_g)",row,"equal",all(r[2]==r[3] for r in row),"T_g",F,f"{time.time()-t0:.0f}s")
