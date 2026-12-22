"""control of f_2, alternatives: scale f_2; also f_1, g_1"""
from fractions import Fraction as Q
import myrows as r
for name,c in (("f2 x0",0),("f2 x1",1),("f2 x2",2)):
    print(name,{(N,h):r.mult('1',2*N,2*(2*N+h),F2=lambda k:c*Q((k-1)*(k-2),24)) for N in (3,4,5) for h in (1,2,3,4,5)})
