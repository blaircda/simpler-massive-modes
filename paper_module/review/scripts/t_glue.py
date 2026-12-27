"""Lemma 8.7 (gluing), numerically: residues of (q^k t1)^nu R_k(t1;t2..) and (q^j t2)^nu R_j(t2;t1,..) at t1=q^{j-k}t2, on the branch
sqrt(t1)=q^{(j-k)/2} sqrt(t2).  R_k = signed k-th term of (refined) without mult, u=1/(q^k t1), g=(t2..t5), times prod_g (1-g/t1)^{-1}.
Also the statement of the text on powers of q, and the other branch for nu integral / half-integral after projection."""
from mpmath import mp, mpf, mpc, exp, sqrt, pi
import itertools
mp.dps=40; q=mpf('0.31'); NT=130
def S(sq,par): 
    out=[]
    for s in itertools.product((1,-1),repeat=4):
        if (s.count(-1)%2==0)==(par==0):
            x=mpf(1)
            for a,b in zip(sq,s): x*=a**b
            out.append(x)
    return out
def term(k,su,sq,skip):                  # su=sqrt(u), sq=sqrt of torus entries; skip: set of (weightvalue-index,mode) factors left out
    u=su**2; V=[(i,s,sq[i]**(2*s)) for i in range(4) for s in (1,-1)]; s8=S(sq,0); c8=S(sq,1); r=mpf(1)
    for i,s,w in V:
        for j in range(1,NT):
            if j==k or (i,s,j) in skip: continue
            r/=(1-u*q**j*w)
    for m in range(1,(k+1)//2):
        if 2*m<k:
            for w in c8: r*=1+sqrt(q)**(k-2*m)*w
    if k%2==0: r*=sum(w for _,_,w in V)+sum(s8)
    for i in range(1,NT):
        for w in s8: r*=1+u*sqrt(q)**(k+2*i)*w
    for j in range(2,k+1): r*=1-u*u*q**j
    for j in range(1,k): r/=1-q**j
    return (-1)**(k-1)*u**(k-1)*q**(k-1)*q**(k//2)*r
# (uq)^N (u q^{N+1})^{k-1}: the N-dependence is (u q^k)^N = t1^{-N}, carried by the torus variable; remaining factor (uq)^{k-1}
def R(k,s1,sq,skip,skipT):               # s1=sqrt(t1)
    su=1/(sqrt(q)**k*s1); r=term(k,su,sq,skip)
    for i in range(4):
        for s in (1,-1):
            if (i,s) in skipT: continue
            r/=(1-sq[i]**(2*s)/s1**2)
    return r
sq0=[mpc('0.83','0.41'),mpc('1.07','-0.2'),mpc('0.9','0.33'),mpc('1.1','0.12')]
worst=0
for k in range(1,6):
    for j in range(1,6):
        if j==k: continue
        s2=sq0[0]; s1=sqrt(q)**(j-k)*s2; rest=sq0[1:]
        # term k: pole factor 1/(1-u q^j t2), u q^j t2 = q^{j-k} t2/t1.  residue in x=t1/(q^{j-k}t2): 1/(1-1/x) ~ 1/(x-1)
        a=R(k,s1,[s2]+rest,{(0,1,j)},set())
        # term j at (t2;t1,...): u'=1/(q^j t2); pole factor 1/(1-u' q^k t1)=1/(1-x) ~ -1/(x-1)
        b=-R(j,s2,[s1]+rest,{(0,1,k)},set())
        worst=max(worst,abs((a+b)/a))
print("max relative |res_k+res_j|, k,j<=5:",mp.nstr(worst,5))
