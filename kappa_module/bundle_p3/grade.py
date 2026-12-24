"""Check: with + = {q,Z,o,s}, - = {Q,z,t,O}, every term of f_k (k=1,2,3) has as many - factors as its source."""
from quot import *
minus=set('QztO'); bad=n=0
for k in range(3):
    dy,de=bd.FB[bd.IX[vec(k,1)]]
    gens=[('y',m,w) for m in range(2,8) for w in km.V]+[('e',l,s) for l in range(1,8) for s in KETS]
    for g in gens:
        for ny,ne,c in (dy if g[0]=='y' else de)(g):
            n+=1; bad+=sum(ty(x) in minus for x in ny+ne)!=(ty(g) in minus)
print("terms",n,"violating the grading",bad)
