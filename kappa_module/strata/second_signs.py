"""Sign of the second-stratum Euler character, irrep by irrep.  A negative value forces odd cohomology of W^(2).
usage: second_signs.py DM numin2 numax2        D=q-2nu from 6 to 6+DM"""
import sys
from second_stratum import *
C=chi2(*map(int,sys.argv[1:4])); T=defaultdict(lambda:[0,0,0,None])
for (D,nu2,L),x in sorted(C.items()):
    c=sum((-1)**i*y for i,y in enumerate(x)); t=T[(D,nu2)]; t[0]+=c>0; t[1]+=c<0
    if c<0:
        t[2]+=not any(x[2:]) and not x[0]
        t[3]=t[3] or (tuple(a/2 for a in L),x)
for (D,nu2),t in sorted(T.items(),key=lambda k:(k[0][1],k[0][0])):
    print(f"nu={nu2/2} D={D} E={D+nu2/2} n={D+nu2+1}: irreps with chi2>0 {t[0]}, <0 {t[1]} (of these with a single Bott piece, in degree 1: {t[2]})",t[3] or "")
