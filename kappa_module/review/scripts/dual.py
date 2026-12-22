# x,x slots, K=D=12 (N=5: polar levels r<=6). F dual to g=1*e_1 : value on the leadless e_1*e_1 (level 6)
from fractions import Fraction as F
import itertools
K=12; pts=[(a,K-a) for a in range(2,K-1)]
def f(l,k): return F(1) if l==1 else (1/(F(k)-F(l,2)) if l%2 else F(int(2*k==l)))
L=[1,3,4,5,6]; gs=[g for g in itertools.product(L,L) if 1 in g and sum(g)<=6]
A=[[f(g[0],a)*f(g[1],b) for (a,b) in pts] for g in gs]; tgt=[f(3,a)*f(3,b) for a,b in pts]
# express e1*e1 in the independent set
n=len(gs); M=[[A[j][i] for j in range(n)]+[tgt[i]] for i in range(len(pts))]; r=0
for c in range(n):
    q=next(i for i in range(r,len(M)) if M[i][c]); M[r],M[q]=M[q],M[r]; iv=1/M[r][c]; M[r]=[x*iv for x in M[r]]
    for i in range(len(M)):
        if i!=r and M[i][c]: t=M[i][c]; M[i]=[x-t*y for x,y in zip(M[i],M[r])]
    r+=1
assert not any(m[-1] for m in M[r:])
print("e_1*e_1 on Delta_12 =",{g:str(M[i][-1]) for i,g in enumerate(gs) if M[i][-1]})
