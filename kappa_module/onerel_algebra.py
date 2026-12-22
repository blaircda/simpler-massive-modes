"""PROOF_ONEREL.md sec. 4: algebra checks, exact.  Letters nabla_A (0..4, even), chi^A (5..9, odd), R = sum_A [nabla_A,chi^A].  Odd derivations
   D^{AB} nabla_C = -delta^A_C chi^B + delta^B_C chi^A,     D^{AB} chi^C = sum_{D,E} eps^{ABCDE} [nabla_D,nabla_E].
 1. D^{AB} R = 0 in the free algebra.   2. {D^{AB},D^{CD}} = ad(-2 eps^{ABCDE} nabla_E) on all letters modulo R (control: sign +2; and: without using R).
 3. DDD Jacobi identity.  4. brackets of D^{iB}, D^{ij} (without D^{45}) close."""
import itertools
from collections import defaultdict
def sgn(p):
    s=1
    for i in range(len(p)):
        for j in range(i): s*=-1 if p[j]>p[i] else 1
    return s
EPS={p:sgn(p) for p in itertools.permutations(range(5))}; PR=list(itertools.combinations(range(5),2))
def let(d,a):
    A,B=d
    if a<5: return {(5+B,):-1} if a==A else {(5+A,):1} if a==B else {}
    o=defaultdict(int)
    for p,e in EPS.items():
        if p[:3]==(A,B,a-5): o[(p[3],p[4])]+=e; o[(p[4],p[3])]-=e
    return o
def D(d,x):
    o=defaultdict(int)
    for w,c in x.items():
        s=1
        for t,a in enumerate(w):
            for l,z in let(d,a).items(): o[w[:t]+l+w[t+1:]]+=c*s*z
            if a>4: s=-s
    return {k:v for k,v in o.items() if v}
R={}
for a in range(5): R[(a,5+a)]=1; R[(5+a,a)]=-1
print("1. D R != 0 for",sum(bool(D(d,R)) for d in PR),"of 10")
def test(c0,useR):
    bad=0
    for d,b in itertools.product(PR,PR):
        for a in range(10):
            o=defaultdict(int)
            for x in (D(d,D(b,{(a,):1})),D(b,D(d,{(a,):1}))):
                for k,v in x.items(): o[k]+=v
            for E in range(5):
                e=c0*EPS.get(d+b+(E,),0); o[(E,a)]-=e; o[(a,E)]+=e
            if useR and a>4:
                z=o.get((0,5),0)
                for k,v in R.items(): o[k]-=z*v
            bad+=any(o.values())
    return bad
print("2. {D,D} identity violated in",test(-2,True),"of 1000; control sign +2:",test(2,True),"; without the relation:",test(-2,False))
jac=0
for a,b,c in itertools.product(PR,PR,PR):
    v=defaultdict(int)
    for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
        for E in range(5):
            e=EPS.get(x+y+(E,),0)
            for l,k in let(z,E).items(): v[l]+=e*k
    jac+=any(v.values())
print("3. DDD Jacobi violated in",jac,"of 1000")
S0=[d for d in PR if d!=(3,4)]; print("4. g-degree of {D,D}: ",sorted({(sum(x<3 and y<3 for x,y in (d,b)),int(E>2)) for d in S0 for b in S0 for E in range(5) if EPS.get(d+b+(E,),0)}),"= pairs (g of D's, g of nabla)")
