"""String spectrum against the free N=4 SYM single-trace spectrum, with the refined pole sum as the lift (GRADED.md sec. 7).
Test at a random point of the Spin(10) torus mod 2^61-1, as series in s=t^(1/2), fermions signed:
   sum_l X_l(t,y)^2 = [Z_SYM - Z_BPS]/T      (Beisert et al. hep-th/0310292 eq. 3.14; Morales-Samtleben hep-th/0411246 eqs. 3.2-3.12)
   Z_SYM = - sum_m phi(m)/m log Z_S(t^m,y^m)  (cyclic words),  X_n = x (A_n(x) - x^2 A_{n-1}(x)).
Control: the unitarity-window lift of bbms_lift/ (equal to the pole sum for n<=13, different from n=14).
Based on the literature subagent's script, checked and rerun.   Usage: python3 sym_spectrum_check.py S seed     (S = 2 Delta_max <= 25; 25 takes ~40 s)"""
import sys,json,random,itertools
from collections import defaultdict
S,seed=int(sys.argv[1]),int(sys.argv[2]); random.seed(seed); sys.argv=['x','14','18']
import sym_match as sm
P=(1<<61)-1; inv=lambda a:pow(a,P-2,P)
u=[random.randrange(2,P) for _ in range(5)]                         # y_i=u_i^2
def det(M):
    M=[r[:] for r in M]; d=1
    for i in range(5):
        k=next((r for r in range(i,5) if M[r][i]),None)
        if k is None: return 0
        if k!=i: M[i],M[k]=M[k],M[i]; d=-d
        d=d*M[i][i]%P; v=inv(M[i][i])
        for r in range(i+1,5):
            f=M[r][i]*v%P
            if f: M[r]=[(a-f*b)%P for a,b in zip(M[r],M[i])]
    return d%P
class Ch:                                   # Spin(10) characters at u, doubled weights w2 (formal: Weyl formula)
    def __init__(s,u): s.u=u; s.c={}; s.den=s.num((0,)*5); s.i=inv(s.den)
    def num(s,w2):
        a=[w2[j]+2*(4-j) for j in range(5)]
        A=[[pow(x,k,P) if k>=0 else inv(pow(x,-k,P)) for k in a] for x in s.u]
        B=[[pow(x,-k,P) if k<=0 else inv(pow(x,k,P)) for k in a] for x in s.u]
        p=[[(x+y)%P for x,y in zip(r,q)] for r,q in zip(A,B)]; m=[[(x-y)%P for x,y in zip(r,q)] for r,q in zip(A,B)]
        return (det(p)+det(m))%P            # common factor cancels in ratio
    def __call__(s,w2):
        w2=tuple(w2)
        if w2 not in s.c: s.c[w2]=s.num(w2)*s.i%P
        return s.c[w2]
def mul(a,b):
    o=[0]*(S+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:S+1-i]):
                if y: o[i+j]=(o[i+j]+x*y)%P
    return o
def recip(a):
    v=inv(a[0]); o=[0]*(S+1); o[0]=v
    for n in range(1,S+1): o[n]=-v*sum(a[k]*o[n-k] for k in range(1,n+1))%P
    return o
def log1(a):                                # log of series with a0=1
    r=recip(a); d=[(k*a[k])%P for k in range(S+1)]; q=mul(d,r); return [0]+[q[k]*inv(k)%P for k in range(1,S+1)]
even=[q for q in itertools.product((1,-1),repeat=5) if q.count(1)%2==0]      # 16_c of paper C: even number of +
odd=[q for q in itertools.product((1,-1),repeat=5) if q.count(1)%2==1]
def mono(u,q,m=1):
    r=1
    for x,e in zip(u,q): r=r*pow(x if e>0 else inv(x),abs(e)*m,P)%P
    return r
def ZS(m):                                  # Z_S(t^m,y^m) = 1-10t+16_s t^3/2-16_c t^5/2+10t^3-t^4
    V=sum(mono(u,tuple(2*e if j==i else 0 for j in range(5)),m) for i in range(5) for e in(1,-1))%P
    s=sum(mono(u,q,m) for q in odd)%P; c=sum(mono(u,q,m) for q in even)%P
    o=[0]*(S+1)
    for k,v in((0,1),(2,-V),(3,s),(5,-c),(6,V),(8,-1)):
        if k*m<=S: o[k*m]=v%P
    return o
phi=lambda n:sum(1 for k in range(1,n+1) if __import__('math').gcd(k,n)==1)
Z=[0]*(S+1)
for m in range(1,S//2+1):
    l=log1(ZS(m)); f=phi(m)*inv(m)%P
    Z=[(a-f*b)%P for a,b in zip(Z,l)]
ch=Ch(u); Bp=[0]*(S+1)
Q=[(-1,)+q for q in itertools.product((1,-1),repeat=4) if q.count(1)%2==0]
sub=defaultdict(int)
for r in range(256):
    w=[0]*5; k=0
    for i in range(8):
        if r>>i&1: w=[a+b for a,b in zip(w,Q[i])]; k+=1
    sub[(tuple(w),k)]+=(-1)**k
for n in range(1,S//2+1):
    for (w,k),c in sub.items():
        if 2*n+k<=S: Bp[2*n+k]=(Bp[2*n+k]+c*ch((2*n+w[0],)+w[1:]))%P
T=[1]+[0]*S
for q in even:
    m=mono(u,q); T=[(T[k]-(m*T[k-1] if k else 0))%P for k in range(S+1)]
T=[(T[k]-(T[k-4] if k>=4 else 0))%P for k in range(S+1)]
for i in range(5):
    for e in(2,-2):
        m=mono(u,tuple(e if j==i else 0 for j in range(5)))
        for k in range(2,S+1): T[k]=(T[k]+m*T[k-2])%P
L=mul([(a-b)%P for a,b in zip(Z,Bp)],recip(T))
# chiral side
def fromdict(X):                            # {(w2,2Delta):m}; sign (-1)^F
    o=[0]*(S+1)
    for (w,D),m in X.items():
        if D<=S: o[D]=(o[D]+(-1)**(w[0]%2)*m*ch(w))%P
    return o
def w2(d): k,l,m,p,q=d; b=p+q; return (2*(k+l+m)+b,2*(l+m)+b,2*m+b,b,q-p)
A=defaultdict(lambda:defaultdict(int))
for (nu2,w,m),v in sm.pole_side().items(): A[m+1][(tuple(w),nu2)]+=v         # nu<=7, n<=18: enough for Delta<=12.5
Af={n:fromdict(A[n]) for n in A}
def XP(n):
    a,b=Af[n],Af.get(n-1,[0]*(S+1)); return [((a[k-2] if k>=2 else 0)-(b[k-6] if k>=6 else 0))%P for k in range(S+1)]
WL=json.load(open('../bbms_lift/data/bbms_unitarity_g8.json'))['levels']
def XW(n): return fromdict({(tuple(g['ambient2']),g['Delta2']):g['mult'] for g in WL[str(n)]['graded']})
def total(f,R):
    o=[0]*(S+1)
    for n in R: x=f(n); o=[(p+q)%P for p,q in zip(o,mul(x,x))]
    return o
first=lambda a,b:next((k/2 for k in range(S+1) if (a[k]-b[k])%P),None)
print(f"seed {seed}: first Delta where string = SYM fails (None: holds to Delta={S/2})")
for N in (10,13,14,16,18): print(f"  levels <= {N}: pole sum {first(total(XP,range(1,N+1)),L)}, window lift {first(total(XW,range(1,N+1)),L)}")
