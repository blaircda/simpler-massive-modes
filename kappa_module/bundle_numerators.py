"""K_E(u) := ch A_E(u) * prod_w (1-u w)  (u: nu=1, level 1; w = weights of the 10) and what is left after the two lowest constraints.
Reads the refined pole sum (output of refined_poles.py); no module input.
G_E = K_E/(1-u^2);  T_E = G_E - (exceptional part) + u^2 T_{E-1}, exceptional part: E=0: 1; E=1/2: G_{1/2}-16 u^{3/2}; E=1: -10u^3+u^4.
usage: bundle_numerators.py poles.json NMAX EMAX2 [show2] [step2]"""
import json,sys,itertools
from collections import defaultdict
R5=(8,6,4,2,0); NM,EM2=int(sys.argv[2]),int(sys.argv[3]); SH=int(sys.argv[4]) if len(sys.argv)>4 else 8
A=defaultdict(lambda:defaultdict(int))
for n,N,l,p,v in json.load(open(sys.argv[1])):
    if l[0]<=N and n<=NM: A[(2*(n-1)-(N+2*p),N+2*p)][(N,)+tuple(l)]+=v
VEC=[tuple(2*s if i==a else 0 for i in range(5)) for a in range(5) for s in (1,-1)]
LAM=[defaultdict(int) for _ in range(11)]
for k in range(11):
    for c in itertools.combinations(VEC,k): LAM[k][tuple(map(sum,zip(*c))) if c else (0,)*5]+=1
def refl(a):
    b=[abs(x) for x in a]
    if len(set(b))<5: return None
    s=(-1)**sum(b[i]<b[j] for i in range(5) for j in range(i+1,5)); o=sorted(b,reverse=True)
    if sum(x<0 for x in a)%2: o[4]=-o[4]
    return tuple(x-r for x,r in zip(o,R5)),s
def dim(L):
    a=[l+r for l,r in zip(L,R5)]; n=d=1
    for i in range(5):
        for j in range(i+1,5): n*=a[i]**2-a[j]**2; d*=R5[i]**2-R5[j]**2
    return n//d
def koszul(M,e,nu2,de):       # coefficient of prod_w(1-x w)*M, x of degree (de,2) doubled
    o=defaultdict(int)
    for k in range(11):
        for L,v in M.get((e-k*de,nu2-2*k),{}).items():
            for w,m in LAM[k].items():
                r=refl(tuple(x+y+z for x,y,z in zip(L,w,R5)))
                if r: o[r[0]]+=(-1)**k*v*m*r[1]
    return o
def strip(M,EM2,top,de,cons,exc=None):   # M*prod/(prod of (1-c)), then remove exc
    G={}; 
    for e in range(EM2+1):
        for nu2 in range(top(e)+1):
            o=koszul(M,e,nu2,de)
            for (a,b,s) in cons:
                for L,v in G.get((e-a,nu2-b),{}).items(): o[L]+=s*v
            if exc:
                for L,v in exc.get((e,nu2),{}).items(): o[L]-=v
            o={L:v for L,v in o.items() if v}
            if o: G[(e,nu2)]=o
    return G
one=(0,)*5; vec=(2,0,0,0,0); s16=(1,1,1,1,1); s16b=(1,1,1,1,-1)
top=lambda e:2*(NM-1)-e
exc={(0,0):{one:1},(2,6):{vec:-1},(2,8):{one:1}}
for j in range(1,40): exc[(1,3+2*j)]={(s16b if j%2 else s16):(-1)**j}
# K=(1-a)(exc+(1-b)T): G=K/(1-a); T=G-exc+bT.  First divide by (1-a), then solve.
G=strip(A,EM2,top,0,[(0,4,1)])
ge={k:min(v.values()) for k,v in G.items()}
T={}
for e in range(EM2+1):
    for nu2 in range(top(e)+1):
        o=defaultdict(int,G.get((e,nu2),{}))
        for L,v in exc.get((e,nu2),{}).items(): o[L]-=v
        for L,v in T.get((e-2,nu2-4),{}).items(): o[L]+=v
        o={L:v for L,v in o.items() if v}
        if o: T[(e,nu2)]=o
ent=sum(len(v) for v in T.values()); neg=sum(v<0 for f in T.values() for v in f.values())
for e in range(min(SH,EM2)+1):
    print(f"E={e/2}: T by nu:",{n/2:sorted([(dim(L) if L[4]>=0 else f'{dim(L)}b') if v==1 else f'{v}x{dim(L)}' for L,v in f.items()],key=str) for (q,n),f in sorted(T.items()) if q==e},"total dim",sum(v*dim(L) for (q,n),f in T.items() if q==e for L,v in f.items()))
up=[(e/2,n/2) for (e,n) in T if n>e+2]; last=max((n-e)/2 for e,n in T)
print(f"n<={NM}, E<={EM2/2}: T has {ent} non-zero entries, negative {neg}; largest nu-E: {last}; nu computed to {top(EM2)/2} at the largest E")
if len(sys.argv)>5:            # second step, x_2 and the constraints at levels 4,5
    T2=strip(T,EM2,top,2,[(4,4,1),(6,4,1),(10,8,-1)]); n2=[(e/2,n/2,{dim(L):v for L,v in f.items() if v<0}) for (e,n),f in sorted(T2.items()) if min(f.values())<0]
    print("second step: T*prod(1-x_2 w)/((1-y^2q^4)(1-y^2q^5)): entries",sum(len(f) for f in T2.values()),"degrees with a negative entry",len(n2),n2[:6])
