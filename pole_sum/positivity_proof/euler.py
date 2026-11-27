import json,sys
from fractions import Fraction
def euler_exps(a, N):
    # a[0]=1 ; find b with prod (1-q^j)^{-b_j} = sum a_n q^n
    import math
    # log derivative: n a_n = sum_{k=1}^n c_k a_{n-k}, c_k = sum_{d|k} d b_d
    c=[0]*(N+1)
    for n in range(1,N+1):
        c[n]=Fraction(n*a[n]-sum(c[k]*a[n-k] for k in range(1,n)),a[0])
    b=[0]*(N+1)
    for k in range(1,N+1):
        b[k]=(c[k]-sum(d*b[d] for d in range(1,k) if k%d==0))/k
    return b
d=json.load(open("results/tight_series_n70.json"))
sp=d["spinor"]
a=sp[3:]
b=euler_exps(a,len(a)-1)
print("spinor/q^3 exps",[str(x) for x in b[1:40]])
