"""Library: the sum over orders of vanishing k of x(t) (STRATA.md sec. 1), evaluated at a random element of the maximal torus of Spin(10), mod p=2^61-1.
Stratum k contributes  sum_w w[ (nu q^k t1)^N b_k(g)/prod(1-g/t1) ] , w over the ten weights of the vector.
b_k is the k-th refined pole term (refined_poles.py), as a rational function, expanded where |nu q^j|>1 for j<k and <1 for j>k.
Grading: D=q-k*nu is bounded below on stratum k, so every coefficient is a finite sum.  All D, q, nu passed doubled.  Reads no data."""
import itertools
P=(1<<61)-1
inv=lambda a: pow(a,P-2,P)
def series(k,s,w,DM):
    """b_k at nu=1/w, g=s^2: (lowest doubled D, coefficients up to doubled D=DM)"""
    t=[x*x%P for x in s]; ti=[inv(x) for x in t]; V=t+ti
    si=[inv(x) for x in s]
    S=[];C=[]
    for e in itertools.product((1,-1),repeat=4):
        m=1
        for a in range(4): m=m*(s[a] if e[a]>0 else si[a])%P
        (S if e.count(-1)%2==0 else C).append(m)
    n=inv(w)     # nu
    # ground: (-1)^(k-1) nu^(k-1) q^(k-1+k//2) ; q^a nu^b has D=a-k b
    # everything as series in d=D^(1/2); collect prefactor exponent 'off' and coefficient 'c'
    c=1; off=0
    def mono(a2,b):  # q^(a2/2) nu^b
        return a2-2*k*b
    if k%2==0: c=P-c
    c=c*pow(n,k-1,P)%P; off+=mono(2*(k-1+k//2),k-1)
    den=[];num=[]    # factors (1-c d^e) with e>0 or e==0
    for j in range(1,k+DM//2+40):
        if j==k: continue
        for v in V:
            a=n*v%P; e=2*(j-k)
            if e>0: den.append((a,e))
            else:   # 1/(1-a d^e)= -a^-1 d^-e /(1-a^-1 d^-e)
                ai=inv(a); c=c*(P-ai)%P; off+=-e; den.append((ai,-e))
    for m in range(2,k+1):      # (1-nu^2 q^m)
        a=n*n%P; e=2*m-4*k
        ai=inv(a); c=c*(P-a)%P; off+=e; num.append((ai,-e))
    for m in range(1,k): den.append((1,2*m))
    m=1
    while 2*m<k:
        for v in C: num.append((P-v,k-2*m))
        m+=1
    if k%2==0: c=c*(sum(V)+sum(S))%P
    for i in range(1,k+DM//2+40):
        for v in S:
            a=n*v%P; e=k+2*i-2*k
            if e>0: num.append((P-a,e))
            elif e==0: c=c*(1+a)%P
            else: c=c*a%P; off+=e; num.append((P-inv(a),-e))
    L=DM-off
    if L<0: return off,[]
    f=[0]*(L+1); f[0]=c
    for a,e in num:
        for d in range(L,e-1,-1): f[d]=(f[d]-a*f[d-e])%P
    for a,e in den:
        for d in range(e,L+1): f[d]=(f[d]+a*f[d-e])%P
    return off,f
def points(s5):
    """the ten fixed points: (sqrt w, sqrt g)"""
    out=[]
    for i in range(5):
        o=[s5[j] for j in range(5) if j!=i]
        # permutation moving i to the front
        out.append((s5[i],o)); oo=o[:]; oo[-1]=inv(oo[-1]); out.append((inv(s5[i]),oo))
    return out
class Strata:
    def __init__(self,s5,k,DM):
        self.k=k; self.pt=[]
        for sw,sg in points(s5):
            w=sw*sw%P; wi=inv(w); d=1
            for x in sg:
                t=x*x%P; d=d*(1-wi*t)%P*(1-wi*inv(t))%P
            m=[P-sg[0]]+sg[1:]
            o,a=series(k,sg,w,DM); o2,b=series(k,m,w,DM); assert o==o2
            h=inv(2); id_=inv(d)
            self.off=o
            self.pt.append((sw,[(x+y)*h%P*id_%P for x,y in zip(a,b)],[(x-y)*h%P*id_%P for x,y in zip(a,b)]))
    def val(self,D2,nu2):
        i=D2-self.off
        if i<0: return 0
        r=0
        for sw,a,b in self.pt:
            r+=(a if nu2%2==0 else b)[i]*pow(sw,nu2,P) if nu2>=0 else (a if nu2%2==0 else b)[i]*pow(inv(sw),-nu2,P)
        return r%P
def weylD5(L2,s5):
    """character of V_Lambda (doubled weight) at t=s^2"""
    rho=(8,6,4,2,0)
    def det(M):
        n=len(M);M=[r[:] for r in M];d=1
        for i in range(n):
            p=next((r for r in range(i,n) if M[r][i]),None)
            if p is None: return 0
            if p!=i: M[i],M[p]=M[p],M[i]; d=-d
            d=d*M[i][i]%P; iv=inv(M[i][i])
            for r in range(i+1,n):
                f=M[r][i]*iv%P
                if f: M[r]=[(x-f*y)%P for x,y in zip(M[r],M[i])]
        return d%P
    si=[inv(x) for x in s5]
    pw=lambda i,e: pow(s5[i],e,P) if e>=0 else pow(si[i],-e,P)
    def num(l):
        a=det([[ (pw(i,e)+pw(i,-e))%P for e in l] for i in range(5)])
        b=det([[ (pw(i,e)-pw(i,-e))%P for e in l] for i in range(5)])
        return (a+b)%P
    l=[a+b for a,b in zip(L2,rho)]
    return num(l)*inv(num(rho))%P
