"""own check of Lemma 1 incl. branches and the parity projection.  mpmath, own product formula"""
import mpmath as mp, random, itertools
mp.mp.dps=50; q=mp.mpf('0.29')
def R(k,t1,s):          # s: square roots of (t2..t5); depends on t1 only through t1
    n=1/(q**k*t1); V=[x*x for x in s]+[1/(x*x) for x in s]
    sp=[mp.fprod(x**e for x,e in zip(s,es)) for es in itertools.product((1,-1),repeat=4)]; pr=[mp.mpf(1)]
    S=[v for v,es in zip(sp,itertools.product((1,-1),repeat=4)) if es.count(-1)%2==0]; C=[v for v,es in zip(sp,itertools.product((1,-1),repeat=4)) if es.count(-1)%2]
    r=mp.mpf(-1)**(k-1)*n**(k-1)*q**(k-1+k//2)*mp.fprod(1-n*n*q**m for m in range(2,k+1))/mp.fprod(1-q**m for m in range(1,k))
    if k%2==0: r*=sum(V)+sum(S)
    h=mp.sqrt(q)
    for m in range(1,k):
        if 2*m<k: r*=mp.fprod(1+h**(k-2*m)*c for c in C)
    for j in range(1,k+90): r/=mp.fprod(1-n*q**j*v for v in V)
    for i in range(1,k+90): r*=mp.fprod(1+n*h**(k+2*i)*c for c in S)
    return r
random.seed(3); worst=0; w2=0; wproj=0; unproj=mp.inf
for tr in range(2):
  s=[mp.mpc(random.uniform(.7,1.4),random.uniform(-.5,.5)) for _ in range(5)]; eps=mp.mpf(10)**-18
  for k in range(1,7):
    for j in range(1,7):
      if j==k: continue
      for sig in (1,-1):
        s1=sig*mp.sqrt(q)**(j-k)*s[1]*mp.sqrt(1+eps); rest=s[2:]
        a=R(k,s1**2,[s[1]]+rest); b=R(j,s[1]**2,[s1]+rest)
        if sig==1: worst=max(worst,abs(1+b/a))
        for nu2 in (3,4):      # full integrand (q^k t1)^nu R_k, with and without projection onto the correct Spin(8) class
            pre=lambda k,s1,g,p: (mp.sqrt(q)**k*s1)**nu2*( (R(k,s1**2,g)+(-1)**nu2*R(k,s1**2,[-g[0]]+g[1:]))/2 if p else R(k,s1**2,g))
            for p in (0,1):
                A=pre(k,s1,[s[1]]+rest,p); B=pre(j,s[1],[s1]+rest,p); x=abs(1+B/A)
                if p: wproj=max(wproj,x)
                elif sig==1: w2=max(w2,x)
                else: unproj=min(unproj,x)
print("k,j<=6: |1+R_j/R_k| max on branch +:",mp.nstr(worst,3)); print("integrands: unprojected, branch +:",mp.nstr(w2,3),"; unprojected, branch -, smallest defect:",mp.nstr(unproj,3),"; projected, both branches:",mp.nstr(wproj,3))
