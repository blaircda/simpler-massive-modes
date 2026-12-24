"""Lemma 1 of STRATA.md: the poles of the k-th and j-th strata terms cancel.  Numerical check at 40 digits.
R_k(t) = k-th term at the fixed point x=t^k e_1, nu=1/(q^k t1), tangent factor included.  At t1=q^(j-k) t2(1+eps): R_k(t1;t2,..)+R_j(t2;t1,..) must be O(1) while each is O(1/eps)."""
import mpmath as mp, random, itertools
mp.mp.dps=40; q=mp.mpf('0.31'); eps=mp.mpf(10)**-14
def R(k,s,ed=lambda k:k//2):   # s = square roots of t1..t5
    t=[x*x for x in s]; n=1/(q**k*t[0]); V=t[1:]+[1/x for x in t[1:]]; S=[]; C=[]
    for e in itertools.product((1,-1),repeat=4):
        m=mp.mpf(1)
        for a in range(4): m*=s[a+1]**e[a]
        (S if e.count(-1)%2==0 else C).append(m)
    r=(-1)**(k-1)*n**(k-1)*q**(k-1+ed(k))
    for m in range(2,k+1): r*=1-n*n*q**m
    for m in range(1,k): r/=1-q**m
    if k%2==0: r*=sum(V)+sum(S)
    for m in range(1,k):
        if 2*m<k:
            for v in C: r*=1+q**(mp.mpf(k)/2-m)*v
    for j in range(1,k+75):       # j=k is the tangent factor 1/prod(1-g/t1)
        for v in V: r/=1-n*q**j*v
    for i in range(1,k+75):
        for v in S: r*=1+n*q**(mp.mpf(k)/2+i)*v
    return r
random.seed(5); worst=0; ctl=mp.inf; cnt=0
for trial in range(2):
    s=[mp.mpc(random.uniform(.7,1.4),random.uniform(-.5,.5)) for _ in range(5)]; s2=s[1:]
    for k in range(1,6):
        for j in range(1,6):
            if j==k: continue
            for inv in (0,1):     # pole at t1=q^(j-k) t2, or at t1=q^(j-k)/t2 (then t2,t5 -> 1/t2,1/t5, a Weyl reflection of Spin(8))
                g=s2 if not inv else [1/s2[0],s2[1],s2[2],1/s2[3]]
                sq=mp.sqrt(q)**(j-k)*g[0]*mp.sqrt(1+eps)
                a=R(k,[sq]+g); b=R(j,[g[0],sq]+g[1:]); assert abs(a)*eps>1e-6
                worst=max(worst,abs(1+b/a)); cnt+=1
                z=lambda k:0
                if (k//2)!=(j//2): ctl=min(ctl,abs(1+R(j,[g[0],sq]+g[1:],z)/R(k,[sq]+g,z)))
print("pairs",cnt,"largest |1+R_j/R_k| at distance 1e-14:",mp.nstr(worst,3),"; control without q^floor(k/2), smallest:",mp.nstr(ctl,3))
