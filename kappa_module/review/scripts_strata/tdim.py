from st import *
from fractions import Fraction
def dim(L):
    e=[x+r for x,r in zip(L,(8,6,4,2,0))]; r=(8,6,4,2,0); n=d=1
    for i in range(5):
        for j in range(i+1,5): n*=(e[i]**2-e[j]**2); d*=(r[i]**2-r[j]**2)
    return n//d
Q=16; P={}
for k in range(1,2*Q+2):
    g=2*Q-2*(k-1+k//2)
    if g<0: break
    P[k]=run("pole",k,g,Q)
# series in s=u^(1/2)
T={}
for E2 in range(0,13):
    M=2*Q-E2; a=[0]*(M+1)
    for nu2 in range(0,M+1):
        if (E2+nu2)%2==0: a[nu2]=sum(m*dim(L) for L,m in pole(P,E2+nu2,nu2).items())
    if E2==0: a[0]=1
    # divide by ch R = (1-u^2)/(1-u)^10
    for _ in range(10):
        for i in range(M,1,-1): a[i]-=a[i-2]
    for i in range(4,M+1): a[i]+=a[i-4]
    if E2-2 in T:
        for i,x in enumerate(T[E2-2]):
            if i+4<=M: a[i+4]+=x
    T[E2]=a; nz={i/2:x for i,x in enumerate(a) if x}
    print("E",E2/2,"T dims by nu",nz if len(nz)<9 else dict(list(nz.items())[:9]),"total",sum(a),"computed to nu",M/2)
u=[1]+[0]*12
c={2:10,3:16,5:-16,6:-10,8:1}
for n in range(1,13): u[n]=sum(c[d]*u[n-d] for d in c if d<=n)
print("U(L) dims",u)
print("sum_q dim A",[sum(sum(m*dim(L) for L,m in pole(P,2*q,nu2).items()) for q in range(Q+1)) for nu2 in range(1,10)])
print("top q",[max([q for q in range(Q+1) if clean(pole(P,2*q,nu2))],default=None) for nu2 in range(2,10)])
