"""Independent check of chi(V5): Weyl/Atiyah-Bott localization over W(D5), exact rationals.
chi_D(z) = (1/|W_L|) sum_{w in W(D5)} w[ [q^D] PE_L(z) / ((1-q e^{eps1}) prod_{j>1}(1-e^{-(eps1-epsj)})(1-e^{-(eps1+epsj)})) ]
compared with sum of SO(10) Weyl characters of the engine's chi at degree D, at random torus points.
Uses no code from chars.py / chi_engine.py."""
import json, sys, random
from fractions import Fraction as F
from itertools import permutations, product
D=int(sys.argv[2]); cand=json.load(open(sys.argv[1]))['so10']
def weyl():
    for p in permutations(range(5)):
        for s in product([1,-1],repeat=5):
            if s.count(-1)%2==0: yield p,s
W=list(weyl()); assert len(W)==1920
def perm_sign(p):
    sg=1
    for i in range(5):
        for j in range(i+1,5):
            if p[i]>p[j]: sg=-sg
    return sg
def mono(s, w2):  # s_i = e^{eps_i/2}; w2 doubled weight
    r=F(1)
    for a,b in zip(s,w2): r*=a**b
    return r
def act(s,p,sg):  # (w.f)(s): evaluate f at w^{-1} s ; we just evaluate at permuted/inverted point (sum over all W so convention irrelevant)
    return [ (s[p[i]] if sg[i]==1 else 1/s[p[i]]) for i in range(5)]
v8=[tuple(2*x if k==j else 0 for k in range(4)) for j in range(4) for x in (1,-1)]
sp=[t for t in product([1,-1],repeat=4)]
c8=[t for t in sp if t.count(-1)%2==1]  # 8c: odd number of minus (chars: 8s even)
def ser_mul(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(D+1)]
def pe_L(s):  # Levi character of V5 content as q-series at point s
    r=[F(1)]+[F(0)]*D
    for m in range(1,D+1):
        # x_m: 8v(0) boson at degree m+1
        if m+1<=D:
            for w in v8:
                e=mono(s,(0,)+w); f=[F(0)]*(D+1)
                k=0
                while k*(m+1)<=D: f[k*(m+1)]=e**k; k+=1
                r=ser_mul(r,f)
        # th_m: 8c(-1/2) fermion at degree m
        for w in c8:
            e=mono(s,(-1,)+w); f=[F(0)]*(D+1); f[0]=F(1); f[m]+=e
            r=ser_mul(r,f)
    return r
def chi_loc(s):
    tot=F(0)
    for p,sg in W:
        t=act(s,p,sg)
        L=pe_L(t)
        e1=mono(t,(2,0,0,0,0))
        den=F(1)
        for j in range(1,5):
            for sgn in (1,-1):
                a=[0]*5; a[0]=2; a[j]=2*sgn
                den*=(1-1/mono(t,a))
        # [q^D] L/(1-q e1)
        val=sum(L[D-k]*e1**k for k in range(D+1))
        tot+=val/den
    return tot/192
RHO=(8,6,4,2,0)
def weyl_char(s,lam):
    num=F(0); den=F(0)
    for p,sg in W:
        sgn=perm_sign(p)
        t=act(s,p,sg)
        num+=sgn*mono(t,[a+r for a,r in zip(lam,RHO)]); den+=sgn*mono(t,RHO)
    return num/den
random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
for trial in range(2):
    s=[F(random.randint(2,9),random.randint(2,9)) for _ in range(5)]
    while len(set(abs(x) for x in s))<5 or any(x==1 for x in s): s=[F(random.randint(2,13),random.randint(2,13)) for _ in range(5)]
    lhs=chi_loc(s)
    rhs=sum(m*weyl_char(s,w) for w,m in cand.get(str(D),[]))
    print(f"degree {D} point {[str(x) for x in s]}: localization == engine chi: {lhs==rhs}")
