"""Extremal part of the refined pole sum in the sector that saturates nu = <Lam,(1,1,1,1,-1)>  (one relation of the SYM algebra acts).
Coordinates w=(L1,L2,L3,L4,-L5): a gl_5 weight; nu = w1+..+w5, p = w2+..+w5.  All weights and q-exponents DOUBLED internally, q-exponent = n-1.
F_k extremal = prod_{n!=k,A} 1/(1-q^n y_A)  prod_{i>=1,A}(1+q^(k/2+i) Y/y_A)  prod_{m<k/2} q^(k/2-m) Y prod_{A<B}(1+q^(k/2-m) y_A y_B/Y)  [sum y_A + Y/y_A, k even],  A,B in 2..5, Y=(y2y3y4y5)^(1/2).
mults(NU2,Q): {w (doubled, dominant for so(10)): {n-1: multiplicity}}.   Reads no data.  Usage: onerel_pole.py NU2 Q : compare with sym_match.pole_side and with the one-relation algebra"""
import sys,itertools
import numpy as np
from collections import defaultdict
def qpoch_inv(j,G):            # 1/(q;q)_j in doubled exponents
    s=np.zeros(G+1,dtype=object); s[0]=1
    for n in range(1,j+1):
        for d in range(2*n,G+1): s[d]+=s[d-2*n]
    return s
def shift(s,e):
    if e==0: return s
    o=np.zeros_like(s)
    if e<len(s): o[e:]=s[:len(s)-e]
    return o
def sm(s,t):
    G=len(s)-1; o=np.zeros(G+1,dtype=object)
    for i in np.nonzero(t)[0]: o[i:]+=t[i]*s[:G+1-i]
    return o
add4=lambda a,b:tuple(x+y for x,y in zip(a,b))
e4=lambda A:tuple(2 if i==A else 0 for i in range(4)); y4=lambda A:tuple(-1 if i==A else 1 for i in range(4))
def mulp(F,T,cap):             # T: list of (weight,series); p (doubled) = sum of weight components
    o={}
    for w,s in F.items():
        for v,t in T:
            x=add4(w,v)
            if sum(x)>cap: continue
            r=sm(s,t); o[x]=o[x]+r if x in o else r
    return o
def Fk(k,G,cap):               # cap: doubled maximal p
    one=np.zeros(G+1,dtype=object); one[0]=1; mono=lambda e:shift(one,e)
    F={(0,0,0,0):one}; m=1
    while 2*m<k:
        h=k-2*m
        F=mulp(F,[((1,1,1,1),mono(h))],10**9)
        for A,B in itertools.combinations(range(4),2):
            v=tuple(1 if i in (A,B) else -1 for i in range(4)); F=mulp(F,[((0,)*4,one),(v,mono(h))],10**9)
        m+=1
    if k%2==0: F=mulp(F,[(e4(A),one) for A in range(4)]+[(y4(A),one) for A in range(4)],10**9)
    F={w:s for w,s in F.items() if sum(w)<=cap}
    for A in range(4):
        J=cap//2
        b=[]
        for j in range(J+1):
            s=shift(qpoch_inv(j,G),2*j)
            if j: s=s-shift(prev,2*k)
            prev=shift(qpoch_inv(j,G),2*j); b.append((tuple(x*j for x in e4(A)),s))
        F=mulp(F,b,cap)
        F=mulp(F,[(tuple(x*j for x in y4(A)),shift(qpoch_inv(j,G),j*k+j*(j+1))) for j in range(J+1)],cap)
    return F
def mults(NU2,Q):
    G=2*Q; out=defaultdict(lambda:np.zeros(G+1,dtype=object)); capall=NU2
    for k in range(1,NU2//2+3):
        F=Fk(k,G,capall); pre=qpoch_inv(k-1,G)
        # gl_4 highest weights
        for A in range(4):
            for B in range(A+1,4):
                v=tuple(-2 if i==A else 2 if i==B else 0 for i in range(4)); o={}
                for w,s in F.items():
                    o[w]=o[w]+s if w in o else s.copy()
                    x=add4(w,v); o[x]=o[x]-s if x in o else -s
                F=o
        for l,s in F.items():
            if not(l[0]>=l[1]>=l[2]>=l[3] and l[2]+l[3]>=0) or not s.any(): continue
            r=sm(s,pre)
            for w1 in range(l[0],NU2-sum(l)+1):
                if (w1-l[0])%2: continue
                e=w1+(k-1)*(w1+2)+2*(k//2)
                if e>G: continue
                out[(w1,)+l]+=(-1)**(k-1)*shift(r,e)
    R={}
    for w,s in out.items():
        assert not s[1::2].any(); d={i//2:int(c) for i,c in enumerate(s) if c}
        if d: R[w]=d
    return R
def algebra(NU2,rel=1):        # gl_5 highest weights of U = T(5+5')/(one relation), doubled weights
    dom=lambda w:all(w[i]>=w[i+1] for i in range(4))
    E=[tuple(2 if i==a else 0 for i in range(5)) for a in range(5)]; X=[tuple(-1 if i==a else 1 for i in range(5)) for a in range(5)]; O=[(1,)*5]
    U={0:{(0,)*5:1}}
    for n in range(1,NU2+1):
        o=defaultdict(int)
        for dg,W,c in ((2,E,1),(3,X,1),(5,O,-rel)):
            for L,m in U.get(n-dg,{}).items():
                for w in W:
                    x=tuple(a+b for a,b in zip(L,w))
                    if dom(x): o[x]+=c*m
        U[n]={L:m for L,m in o.items() if m}
    return U
if __name__=="__main__":
    NU2,Q=int(sys.argv[1]),int(sys.argv[2]); R=mults(NU2,Q); U=algebra(NU2); T=algebra(NU2,0)
    sys.argv=['x',str(min(NU2,10)),'22']
    import sym_match as smm
    A=defaultdict(dict)
    for (n2,L,m),v in smm.pole_side().items():
        if L[0]+L[1]+L[2]+L[3]-L[4]==n2: A[L[:4]+(-L[4],)][m]=v
    chk=[w for w in A if A[w]!={a:b for a,b in R.get(w,{}).items() if a<=21}]
    print("entries compared with sym_match.pole_side (nu<=5, n<=22):",len(A),"differ",len(chk),chk[:2])
    for n2 in range(1,NU2+1):
        ks=[w for w in R if sum(w)==n2]; tot=[w for w in set(ks)|{w for w in U[n2] if w[3]+w[4]>=0} if sum(R.get(w,{}).values())!=U[n2].get(w,0)]
        print(f"nu={n2/2:g}: irreps {len(ks)}, relation acts on {sum(U[n2].get(w,0)!=T[n2].get(w,0) for w in ks)}, total != algebra {len(tot)}, min coefficient {min([min(R[w].values()) for w in ks],default=None)}, largest n {max([max(R[w])+1 for w in ks],default=0)}",flush=True)
