"""referee (f): Theorem D (displayed formula, own code) against kappa_module.block (kernel in the slice module) at irreps not in the author's list.
usage: modD.py maxsec l1 l2 l3 m [...]  doubled, Lambda=(l1,l2,l3,m+1,m); from the lowest level"""
import sys,time
TB=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); sys.argv=['x']
import kappa_module as km
from poles import thmD
t0=time.time()
for z in range(0,len(a),4):
    l1,l2,l3,m=a[z:z+4]; f=thmD((l1,l2,l3,m+2,-m)); nu2=l1+l2+l3+2; p=(nu2-l1)//2; row=[]; last=0; ok=True; skip=[]
    for e in range((l1+1)//2,max(f)+3):
        D2=2*e-l1
        if D2<=0: continue
        if time.time()-t0+2.5*last>TB: skip.append(e+1); continue
        t1=time.time()
        try: r=km.block(((l2,l3,m+2,m),l1,D2,p,777))
        except MemoryError: skip.append(e+1); last=1e9; continue
        ok&=r[3]==f.get(e,0); row.append((e+1,r[3],f.get(e,0))); last=time.time()-t1
    print("Lambda",(l1/2,l2/2,l3/2,m/2+1,m/2),"(n, module, Theorem D)",row,"equal",ok,"not computed n",skip,f"{time.time()-t0:.0f}s",flush=True)
