"""The three families the split model misses in range: (f,b)=(3,2) 8c, (4,2) singlet, (4,3) 8v  (f = T-degree, b = x_1-degree).
Lead of an x slot : x_1^i + (c/2)(k-1) (T g^i x1slash T);  lead of an S slot : Y + (c/6)(k'-2) g^i T (T g^i x1slash T),  Y = x1slash T.
The k-linear insertions I_1, I_2 must not cancel in the contractions below.  Exact arithmetic mod p with a null x_1."""
import itertools, random, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from d_algebra_check import g
P=2147483629; random.seed(3)
def gm(A,B):
    o={}
    for a,x in A.items():
        for b,y in B.items():
            if a&b: continue
            s=0; q=a>>1
            while q: s+=bin(q&b).count('1'); q>>=1
            k=a|b; o[k]=(o.get(k,0)+(-1)**s*x*y)%P
    return {k:v for k,v in o.items() if v}
def ga(*L):
    o={}
    for A in L:
        for k,v in A.items(): o[k]=(o.get(k,0)+v)%P
    return {k:v for k,v in o.items() if v}
sc=lambda A,c:{k:v*c%P for k,v in A.items() if v*c%P}
while True:                                   # random null vector mod p
    x=[random.randrange(P) for _ in range(7)]; q=(-sum(a*a for a in x))%P
    if pow(q,(P-1)//2,P)==1: break
def sqrt(n):                                   # Tonelli-Shanks
    Q=P-1; s=0
    while Q%2==0: Q//=2; s+=1
    zz=next(z for z in range(2,99) if pow(z,(P-1)//2,P)==P-1); m,c,t,r=s,pow(zz,Q,P),pow(n,Q,P),pow(n,(Q+1)//2,P)
    while t!=1:
        i=0; u=t
        while u!=1: u=u*u%P; i+=1
        b=pow(c,1<<(m-i-1),P); m,c,t,r=i,b*b%P,t*b*b%P,r*b%P
    return r
x.append(sqrt(q)); assert sum(a*a for a in x)%P==0
R8=range(8); T=[{1<<a:1} for a in R8]; h=pow(2,P-2,P); s6=pow(6,P-2,P)
Y=[ga(*[sc(T[d],sum(x[i]*g[i][a][d] for i in R8)) for d in R8]) for a in R8]
gT=[[ga(*[sc(T[d],g[i][a][d]) for d in R8 if g[i][a][d]]) for a in R8] for i in R8]      # (g^i T)_a
TT=[ga(*[gm(gT[i][a],Y[a]) for a in R8]) for i in R8]                                     # T g^i x1slash T
Ix=[sc(t,h) for t in TT]; IS=[sc(ga(*[gm(gT[i][a],TT[i]) for i in R8]),s6) for a in R8]
X=[{0:v} for v in x]
def c8(V,Sp): return [ga(*[sc(gm(V[i],Sp[a]),g[i][a][d]) for i in R8 for a in R8 if g[i][a][d]]) for d in R8]
def dot(A,B): return ga(*[gm(A[a],B[a]) for a in R8])
def gij(i,j,a,b): return sum(g[i][a][d]*g[j][b][d] for d in R8)*(i!=j)
G2={(i,j):[(a,b,gij(i,j,a,b)) for a in R8 for b in R8 if gij(i,j,a,b)] for i in R8 for j in R8}
def v8(V,A,B): return [ga(*[sc(gm(V[i],gm(A[a],B[b])),k) for i in R8 for a,b,k in G2[(i,j)]]) for j in R8]
z=lambda L: all(not e for e in L); df=lambda A,B:[ga(p,sc(q,P-1)) for p,q in zip(A,B)]
prop=lambda A,B: next((v*pow(b[k],P-2,P)%P for a,b in zip(A,B) for k,v in a.items() if k in b),None)
sg=lambda c: None if c is None else next((f"{n}/{d}" for d in range(1,40) for n in range(-60,60) if (c*d-n)%P==0),"?")
print("leads vanish: 8c",z(c8(X,Y)),"| singlet",not dot(Y,Y),"| 8v",z(v8(X,Y,Y)))
A,B=c8(Ix,Y),c8(X,IS); print("8c   (3,2): I_1 zero",z(A),"I_2 zero",z(B),"I_1/I_2 =",sg(prop(A,B)),"| I_1-I_2 nonzero:",not z(df(A,B)))
a,b=[dot(IS,Y)],[dot(Y,IS)]; print("1    (4,2): I_1/I_2 =",sg(prop(a,b)),"| I_1-I_2 nonzero:",not z(df(a,b)))
A,B,C=v8(Ix,Y,Y),v8(X,IS,Y),v8(X,Y,IS); print("8v   (4,3): I_1/I_2 =",sg(prop(A,B)),"I_3/I_2 =",sg(prop(C,B)),"| not all equal:",not(z(df(A,B)) and z(df(B,C))))
