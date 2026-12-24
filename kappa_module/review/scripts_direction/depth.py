"""How long can a regular sequence of linear forms of x_1 on H be, if Conjecture K_nu holds?  (1-yq)^k Res_{SO(10-k)} A must be >= 0 if k generic linear forms are a regular sequence on H.
k<=2 is forced (B normal).  k up to 9 would be Cohen-Macaulay over the null cone of x_1.  Usage: depth.py r.json NMAX"""
import json,sys,itertools
from math import comb
from collections import defaultdict
d=json.load(open(sys.argv[1])); NM=int(sys.argv[2])
R=defaultdict(lambda:defaultdict(int))
for n,N,l,p,v in d:
    if l[0]<=N and (N-l[0])%2==0 and n<=NM: R[(n,N+2*p)][(N,)+tuple(l)]+=v
def branch(f,D):      # SO(D)->SO(D-1), doubled weights
    o=defaultdict(int); r=D//2
    for L,v in f.items():
        if D%2==0: rng=[range(L[i+1] if i<r-2 else abs(L[i+1]),L[i]+1,2) for i in range(r-1)]
        else: rng=[range(L[i+1],L[i]+1,2) for i in range(r-1)]+[range(-L[r-1],L[r-1]+1,2)]
        for m in itertools.product(*rng): o[m]+=v
    return o
for k in range(1,10):
    D=11-k                       # branch SO(D)->SO(D-1)
    if D>=3 or D==2:
        if D==2: R={key:{():sum(f.values())} for key,f in R.items()}
        else: R={key:branch(f,D) for key,f in R.items()}
    tot=neg=0; ex=[]
    for n in range(1,NM+1):
        for nu in range(0,2*n+1):
            o=defaultdict(int)
            for i in range(k+1):
                for m,v in R.get((n-i,nu-2*i),{}).items(): o[m]+=(-1)**i*comb(k,i)*v
            for m,v in o.items():
                tot+=v!=0
                if v<0: neg+=1; ex.append((n,nu/2,m,v))
    print(f"k={k} (SO({10-k})): n<={NM}, nonzero {tot}, negative {neg}",ex[:2],flush=True)
