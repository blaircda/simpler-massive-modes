"""Necessary condition for Conjecture K_nu. H=B^kappa with B normal, so two independent linear forms in x_1 are a regular sequence on H
(x f = y g with f,g in H => f = y h, h in B, and h is invariant because y is). Hence, graded by (n,nu):
 (1) Res9 A_{n,nu} - Res9 A_{n-1,nu-1} >= 0     (H/X H, SO(9))
 (2) Res8 A_{n,nu} - 2 Res8 A_{n-1,nu-1} + Res8 A_{n-2,nu-2} >= 0   (H/(X,X')H, SO(8))
Control: shift nu by 0 or by 2 instead of 1.   Usage: regseq.py r.json NMAX9 NMAX8"""
import json,sys,itertools
from collections import defaultdict
d=json.load(open(sys.argv[1])); N9,N8=int(sys.argv[2]),int(sys.argv[3])
A=defaultdict(dict)
for n,N,l,p,v in d:
    if l[0]<=N and (N-l[0])%2==0 and n<=N9: A[(n,N+2*p)][(N,)+tuple(l)]=v
def res9(f):
    o=defaultdict(int)
    for L,v in f.items():
        for m in itertools.product(range(L[1],L[0]+1,2),range(L[2],L[1]+1,2),range(L[3],L[2]+1,2),range(abs(L[4]),L[3]+1,2)): o[m]+=v
    return o
def res8(f):
    o=defaultdict(int)
    for L,v in f.items():
        for m in itertools.product(range(L[1],L[0]+1,2),range(L[2],L[1]+1,2),range(L[3],L[2]+1,2),range(-L[3],L[3]+1,2)): o[m]+=v
    return o
R9={k:res9(f) for k,f in A.items()}
def comb(R,k,cs,sh):
    o=defaultdict(int)
    for i,c in enumerate(cs):
        for m,v in R.get((k[0]-i,k[1]-sh*i),{}).items(): o[m]+=c*v
    return o
for sh in (2,0,4):
    neg=tot=0; first=None
    for n in range(1,N9+1):
        for nu in range(0,2*n+1):
            for m,v in comb(R9,(n,nu),(1,-1),sh).items():
                if v: tot+=1
                if v<0: neg+=1; first=first or (n,nu/2,m,v)
    print("SO(9), nu shift",sh/2,"n<=",N9,"nonzero",tot,"negative",neg,first,flush=True)
R8={k:res8(f) for k,f in R9.items() if k[0]<=N8}
for sh in (2,0):
    neg=tot=0; first=None
    for n in range(1,N8+1):
        for nu in range(0,2*n+1):
            for m,v in comb(R8,(n,nu),(1,-2,1),sh).items():
                if v: tot+=1
                if v<0: neg+=1; first=first or (n,nu/2,m,v)
    print("SO(8), nu shift",sh/2,"n<=",N8,"nonzero",tot,"negative",neg,first,flush=True)
# sanity: dimension of the SO(9) object against dims of A
rho9=(7,5,3,1)
def dim9(m):
    a=[x+r for x,r in zip(m,rho9)]; nu=de=1
    for i in range(4):
        nu*=a[i]; de*=rho9[i]
        for j in range(i+1,4): nu*=a[i]**2-a[j]**2; de*=rho9[i]**2-rho9[j]**2
    return nu//de
print("dims Res9 A_n",[sum(v*dim9(m) for k,f in R9.items() if k[0]==n for m,v in f.items()) for n in range(1,N9+1)])
print("entries of A used",sum(len(f) for f in A.values()))
