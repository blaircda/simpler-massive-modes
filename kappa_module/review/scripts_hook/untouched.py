"""which Spin(10) irreps have the same multiplicity in U(L)* and in the free algebra on 10+16' (relations do not change it)?  own code, doubled weights. usage untouched.py NU2"""
import sys,itertools
from collections import defaultdict
N=int(sys.argv[1])
V=[tuple(2*s if i==a else 0 for i in range(5)) for a in range(5) for s in (1,-1)]
S=[w for w in itertools.product((1,-1),repeat=5) if w.count(-1)%2==0]; C=[tuple(-x for x in w) for w in S]
dom=lambda w:all(w[i]>=w[i+1] for i in range(4)) and w[3]>=-w[4]
def t(M,W):
    o=defaultdict(int)
    for L,m in M.items():
        for w in W:
            x=tuple(a+b for a,b in zip(L,w))
            if dom(x): o[x]+=m
    return o
def comb(parts):
    o=defaultdict(int)
    for M,c in parts:
        for L,m in M.items(): o[L]+=c*m
    return {L:m for L,m in o.items() if m}
Z={(0,)*5:1}; U={0:Z}; F={0:Z}; g=lambda X,n:X.get(n,{})
for n in range(1,N+1):
    F[n]=comb([(t(g(F,n-2),V),1),(t(g(F,n-3),S),1)])
    U[n]=comb([(t(g(U,n-2),V),1),(t(g(U,n-3),S),1),(t(g(U,n-5),C),-1),(t(g(U,n-6),V),-1),(g(U,n-8),1)])
for n in range(0,N+1):
    same=[L for L in U[n] if U[n][L]==F[n].get(L,0)]; fam=[L for L in U[n] if L[0]+L[1]+L[2]==n and L[3]==L[4]]
    xi=lambda L:L[0]+L[1]+L[2]+L[3]-L[4]
    print(f"nu={n/2:g}: irreps in U {len(U[n])}, untouched {len(same)}, family of Thm C {len(fam)}, family all untouched {set(fam)<=set(same)}, untouched outside the family {[tuple(x/2 for x in L) for L in sorted(set(same)-set(fam))]}, saturating bound {sum(xi(L)==n for L in U[n])}, min mult {min(U[n].values()) if U[n] else None}")
