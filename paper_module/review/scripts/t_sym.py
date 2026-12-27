"""(a) Conjecture S on the pole sum: sum_n A_{n,nu} against U(L)*_nu from eq. (UL), for nu where the data reach far enough;
(b) T_E of eq. (TE): integrality is automatic, sign is tested, T_{3/2}, T_2 compared with the text.   usage: t_sym.py A16.json nmax"""
import json,sys,itertools
from collections import defaultdict
A=defaultdict(dict); NM=int(sys.argv[2])
for e,nu,L,c in json.load(open(sys.argv[1])): A[(e,nu)][tuple(L)]=c
RHO=(8,6,4,2,0)
def refl(w):
    y=[a+b for a,b in zip(w,RHO)]; ab=[abs(x) for x in y]
    if len(set(ab))<5: return 0,None
    neg=0 if 0 in ab else sum(x<0 for x in y)%2
    o=sorted(range(5),key=lambda i:-ab[i]); inv=sum(o[i]>o[j] for i in range(5) for j in range(i+1,5)); z=[ab[i] for i in o]
    if neg: z[4]=-z[4]
    return (-1)**inv,tuple(a-b for a,b in zip(z,RHO))
V10=[tuple(2*s if i==a else 0 for i in range(5)) for a in range(5) for s in (1,-1)]
S16=[w for w in itertools.product((1,-1),repeat=5) if w.count(-1)%2==0]; B16=[w for w in itertools.product((1,-1),repeat=5) if w.count(-1)%2==1]
def tens(X,wts,c=1):
    o=defaultdict(int)
    for L,m in X.items():
        for w,k in wts.items():
            s,l=refl(tuple(a+b for a,b in zip(L,w)))
            if s: o[l]+=s*m*k*c
    return o
def ad(a,b,c=1):
    o=defaultdict(int,a)
    for k,v in b.items(): o[k]+=c*v
    return {k:v for k,v in o.items() if v}
cnt=lambda l:{w:l.count(w) for w in set(l)}
U={0:{(0,)*5:1}}
for nu in range(1,20):
    r={}
    for d,w,s in ((2,cnt(V10),1),(3,cnt(S16),1),(5,cnt(B16),-1),(6,cnt(V10),-1),(8,{(0,)*5:1},1)):
        if nu-d in U: r=ad(r,tens(U[nu-d],w,s))
    U[nu]=r
for nu in range(0,20):
    tot={}; last=0
    for e in range(0,2*NM-2-nu+1):
        if (e+nu)%2==0 and A.get((e,nu)): tot=ad(tot,A[(e,nu)]); last=(e+nu)//2+1
    miss=ad(U[nu],tot,-1)
    print(f"nu={nu/2}: irreps in U {len(U[nu])}, sum_n<={NM} A equal: {not miss}; last contributing n {last}; difference {dict(list(miss.items())[:3])}")
L10=[defaultdict(int) for _ in range(11)]; L10[0][(0,)*5]=1
for v in V10:
    for k in range(9,-1,-1):
        for w,c in list(L10[k].items()): L10[k+1][tuple(a+b for a,b in zip(v,w))]+=c
def divR(X):                        # X: {nu2: char}; times det(1-ug)/(1-u^2)
    o={}
    for nu,ch in X.items():
        for k in range(11): o[nu+2*k]=ad(o.get(nu+2*k,{}),tens(ch,L10[k],(-1)**k))
    for nu in range(min(o),max(o)+1):
        if nu-4 in o: o[nu]=ad(o.get(nu,{}),o[nu-4])
    return o
def dim(L):
    a=[x+y for x,y in zip(L,RHO)]; n=d=1
    for i in range(5):
        for j in range(i+1,5): n*=a[i]**2-a[j]**2; d*=RHO[i]**2-RHO[j]**2
    return n//d
# seeds: the relation (TE) does not hold at E=1/2, 1; the notes put T_{1/2}=16 u^{3/2}, T_1=45 u^2 by hand (not said in the draft).
SEED=len(sys.argv)<=3                # any third argument: use (TE) itself at E=1/2, 1 instead (then T_E has negative coefficients)
T={1:{3:{(1,1,1,1,1):1}},2:{4:{(2,2,0,0,0):1}}} if SEED else {}
for e in range(3 if SEED else 1,2*NM-3):
    cap=2*NM-2-e                    # nu2 available
    X={nu:A[(e,nu)] for nu in range(0,cap+1) if (e+nu)%2==0 and A.get((e,nu))}
    if not X: T[e]={}; continue
    q=divR(X); t={k:v for k,v in q.items() if k<=cap}
    for k,v in T.get(e-2,{}).items():
        if k+4<=cap: t[k+4]=ad(t.get(k+4,{}),v)
    T[e]={k:v for k,v in t.items() if v}
    neg=sum(c<0 for v in T[e].values() for c in v.values())
    if e in (3,4): print("T",e/2,{k/2:[dim(L)*c for L,c in v.items()] for k,v in T[e].items()})
    print(f"E={e/2} nu<={cap/2}: irreps in T_E {sum(len(v) for v in T[e].values())} negative {neg}")
