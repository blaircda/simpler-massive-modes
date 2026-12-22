"""Theorem C against kappa_module.block for further Lam. usage modC.py seconds l1 l2 l3 m [...] doubled"""
import sys,time
sys.path.insert(0,'../..')
import kappa_module as km
from myform import thmC
T=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); t0=time.time()
for i in range(0,len(a),4):
    l1,l2,l3,m=a[i:i+4]; f=thmC(l1,l2,l3,m); p=(l2+l3)//2; row=[]; skip=[]; bad=0
    lo=max(0,(l1+1)//2)
    for e in range(l1//2,max(f)+3):
        D2=2*e-l1
        if D2<=0: 
            continue
        if time.time()-t0>T: skip.append(e+1); continue
        k=km.block(((l2,l3,m,m),l1,D2,p,777))[3]; row.append((e+1,k)); bad+=k!=f.get(e,0)
    print(f"({l1}/2,{l2}/2,{l3}/2,{m}/2,{m}/2) nu={(l1+l2+l3)/2:g} p={p}: wrong {bad}, n {row[0][0]}..{row[-1][0]}, total {sum(x[1] for x in row)} (formula {sum(f.values())}), skipped {skip}  {time.time()-t0:.0f}s",flush=True)
