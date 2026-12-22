"""Candidate rule for the level n on words in nabla (10) and chi (16'): n-1 = #nabla + 2 #chi + maj(word), maj = graded major index.
Free words with this statistic:  W = sum over multisets of r letters of  [r; m]_q prod_{chi letters} q^(m(m-1)/2) x^m   (relations of the SYM algebra ignored).
Compared, irrep by irrep and power by power of q, with the refined pole sum at the same nu.   Verification script.
Columns: exact; same total but q-powers differ; totals differ (there the relations of the algebra act).  Controls: chi weight 1 or 3 instead of 2.
Usage: maj_rule.py NU2MAX NMAX [chi weight]"""
import sys,itertools
from collections import defaultdict
NU2,NM=int(sys.argv[1]),int(sys.argv[2]); WC=int(sys.argv[3]) if len(sys.argv)>3 else 2
sys.argv=['x',str(NU2),str(NM)]
import sym_match as sm
V=sm.VW; C=sm.SP                                   # SP: highest weight (1/2)^5
Q=60
def pm(a,b):
    o=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): o[i+j]+=x*y
    return o
qf=[[1]]
for i in range(1,12): qf.append(pm(qf[-1],[1]*i))
def pd(a,b):
    a=a[:]; q=[0]*(len(a)-len(b)+1)
    for i in range(len(q)-1,-1,-1):
        q[i]=a[i+len(b)-1]
        if q[i]:
            for j,y in enumerate(b): a[i+j]-=q[i]*y
    assert not any(a); return q
MN={}
def multinom(ms):
    ms=tuple(sorted(ms))
    if ms not in MN:
        n=qf[sum(ms)]
        for m in ms: n=pd(n,qf[m])
        MN[ms]=n
    return MN[ms]
# Weyl numerator: sum_w sgn(w) e^(rho-w rho)
RHO=(8,6,4,2,0); NUMR=[]
for p in itertools.permutations(range(5)):
    s=1
    for i in range(5):
        for j in range(i): s*=-1 if p[j]>p[i] else 1
    for e in itertools.product((1,-1),repeat=5):
        if e.count(-1)%2==0: NUMR.append((s,tuple(RHO[i]-e[i]*RHO[p[i]] for i in range(5))))
A=defaultdict(dict)
for (nu2,L,m),v in sm.pole_side().items(): A[(nu2,L)][m]=v
tot=[0,0,0]; ex=[]
for nu2 in range(1,NU2+1):
    W=defaultdict(lambda:defaultdict(int))
    for b in range(0,nu2//3+1):
        if (nu2-3*b)%2: continue
        a=(nu2-3*b)//2; r=a+b
        ea=[(tuple(map(sum,zip(*c))) if c else (0,)*5,[c.count(x) for x in sorted(set(c))]) for c in itertools.combinations_with_replacement(V,a)]
        eb=[(tuple(map(sum,zip(*c))) if c else (0,)*5,[c.count(x) for x in sorted(set(c))]) for c in itertools.combinations_with_replacement(C,b)]
        ga=defaultdict(int); gb=defaultdict(int)
        for w,m in ea: ga[(w,tuple(sorted(m)))]+=1
        for w,m in eb: gb[(w,tuple(sorted(m)))]+=1
        for (w1,m1),c1 in ga.items():
            for (w2,m2),c2 in gb.items():
                sh=a+WC*b+sum(m*(m-1)//2 for m in m2); d=W[tuple(x+y for x,y in zip(w1,w2))]
                for i,x in enumerate(multinom(m1+m2)): d[i+sh]+=c1*c2*x
    irr={}
    for L in list(W):
        if all(L[i]>=L[i+1] for i in range(4)) and L[3]>=-L[4]:
            o=defaultdict(int)
            for s,mu in NUMR:
                x=W.get(tuple(p+q for p,q in zip(L,mu)))
                if x:
                    for k,v in x.items(): o[k]+=s*v
            o={k:v for k,v in o.items() if v}
            if o: irr[L]=o
    c=[0,0,0]; fail=[]
    for L in set(irr)|{l for (m,l) in A if m==nu2}:
        w=irr.get(L,{}); t=A.get((nu2,L),{})
        k=0 if w==t else (1 if sum(w.values())==sum(t.values()) else 2); c[k]+=1; tot[k]+=1
        if k: fail.append((tuple(x/2 for x in L),dict(sorted(w.items())),dict(sorted(t.items()))))
        else: ex.append((nu2,L))
    print(f"nu={nu2/2:g}: irreps {sum(c)}: exact {c[0]}, same total but other q-powers {c[1]}, totals differ {c[2]}",("  first failures (Lam, rule, pole sum): "+str(sorted(fail,key=lambda z:-sum(map(abs,z[0])))[:3]) if fail else ""),flush=True)
print("total",tot,"chi weight",WC)
xi=lambda L:(L[0]+L[1]+L[2]+L[3]-L[4])
G=defaultdict(lambda:[0,0])
for (nu2,L) in A: G[(nu2-xi(L))/2][0 if (nu2,L) in ex else 1]+=1
print("by gap nu-<Lam,xi> (0 = saturates the unitarity bound): {gap: [exact, not exact]}",dict(sorted(G.items())))
