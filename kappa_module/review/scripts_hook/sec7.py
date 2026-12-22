"""sec. 7: bound-saturating irreps of U(L)* against gl_5: letters 5 + 5' and one relation of degree 5/2. own code; usage sec7.py NU2"""
import sys,itertools
from collections import defaultdict
N=int(sys.argv[1]); dom5=lambda w:all(w[i]>=w[i+1] for i in range(4)); dom=lambda w:dom5(w) and w[3]>=-w[4]
def t(M,W,d):
    o=defaultdict(int)
    for L,m in M.items():
        for w in W:
            x=tuple(a+b for a,b in zip(L,w))
            if d(x): o[x]+=m
    return o
def comb(ps):
    o=defaultdict(int)
    for M,c in ps:
        for L,m in M.items(): o[L]+=c*m
    return {L:m for L,m in o.items() if m}
V=[tuple(2*s if i==a else 0 for i in range(5)) for a in range(5) for s in (1,-1)]
S=[w for w in itertools.product((1,-1),repeat=5) if w.count(-1)%2==0]; C=[tuple(-x for x in w) for w in S]
E=[tuple(2 if i==a else 0 for i in range(5)) for a in range(5)]; X=[tuple(-1 if i==a else 1 for i in range(5)) for a in range(5)]; O=[(1,)*5]   # flipped 5th coordinate
g=lambda X,n:X.get(n,{}); U={0:{(0,)*5:1}}; G={0:{(0,)*5:1}}; bad=tot=0
for n in range(1,N+1):
    U[n]=comb([(t(g(U,n-2),V,dom),1),(t(g(U,n-3),S,dom),1),(t(g(U,n-5),C,dom),-1),(t(g(U,n-6),V,dom),-1),(g(U,n-8),1)])
    G[n]=comb([(t(g(G,n-2),E,dom5),1),(t(g(G,n-3),X,dom5),1),(t(g(G,n-5),O,dom5),-1)])
    sat={L:m for L,m in U[n].items() if L[0]+L[1]+L[2]+L[3]-L[4]==n}
    # Weyl group of gl_5 inside so(10): flip 5th coordinate; dominance (L1>=..>=L4>=-L5)
    H={L[:4]+(-L[4],):m for L,m in G[n].items()}
    H={L:m for L,m in H.items()}
    nd=[L for L in H if not dom(L)]
    tot+=len(sat); bad+=sat!={L:m for L,m in H.items() if dom(L)}
print("levels nu<=",N/2,"saturating irreps",tot,"nu with a mismatch",bad)
