import kappa_module as km, time
for c in (777,0): print("singlet n=5 p=2 c",c,km.block(((0,0,0,0),0,8,2,c)))
import sys
from collections import defaultdict
sys.argv=['x','14','20']
import sym_match as sm
def formula(l,N2,D2,p):
    t=0
    for k in range(1,p+2):
        d=D2-(k-1)*(N2+2)-2*(k//2)
        if d<0: continue
        x=sm.term(k,d,p-k+1)[d].get(p-k+1)
        if x: t+=(-1)**(k-1)*sm.irreps(x).get(l,0)
    return t
for N2,D2 in ((6,20),(8,24)):
    t=time.time(); r=km.block(((2,0,0,0),N2,D2,3,777)); print("8_v p=3 N",N2/2,"D",D2/2,"module",r[3],"formula",formula((2,0,0,0),N2,D2,3),"basis",r[1],f"{time.time()-t:.0f}s",flush=True)
