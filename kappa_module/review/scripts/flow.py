"""Independent check. Slice near phi=0: x+=phi t+z t^2, T=T1 t, x_perp=x1 t+y3 t^3+y4 t^4+..., S=S1 t+S2 t^2+...
Residual kappa (single 8s parameter k), finite phi:  w~ = [xslash_perp(tau)/tau] k, tau=-phi/z ; dT=w~ ; dz=-2c w~.T ;
 dS=xslash_perp w~/(phi+z t) + aslash T t ; dx=-c[w~ t g dS' + (xslash w~ t/(phi+zt)) g T] + a (phi t+z t^2), a fixed by mode 2 = 0.
Map to phi!=0 slice by the kappa_1-flow (T->0) and s=t+z t^2/(2 phi). Test: xhat_k, Shat_k invariant, exact mod p, with odd parameter eps."""
import random, sys, itertools
P=2147483629; random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 5)
inv=lambda a:pow(a%P,P-2,P)
# gamma matrices: 8x8 blocks from Clifford algebra by tensor products (not octonions)
import numpy as np
I2=np.eye(2,dtype=int); X=np.array([[0,1],[1,0]]); Z=np.array([[1,0],[0,-1]]); E=np.array([[0,1],[-1,0]])
def kr(*a):
    o=np.eye(1,dtype=int)
    for m in a: o=np.kron(o,m)
    return o
g=[kr(E,E,E),kr(I2,X,E),kr(I2,Z,E),kr(X,E,I2),kr(Z,E,I2),kr(E,I2,X),kr(E,I2,Z),kr(I2,I2,I2)]  # GSW 8x8 (a,adot)
for i in range(8):
    for j in range(8): assert ((g[i]@g[j].T+g[j]@g[i].T)==2*(i==j)*np.eye(8,dtype=int)).all(); assert ((g[i].T@g[j]+g[j].T@g[i])==2*(i==j)*np.eye(8,dtype=int)).all()
G=[[[int(g[i][a][b]) for b in range(8)] for a in range(8)] for i in range(8)]
MAXD=5
def gm(A,B,md=MAXD):
    o={}
    for a,x in A.items():
        na=bin(a).count('1')
        for b,y in B.items():
            if a&b or na+bin(b).count('1')>md: continue
            s=0;q=a>>1
            while q: s+=bin(q&b).count('1'); q>>=1
            k=a|b; o[k]=(o.get(k,0)+(-x*y if s&1 else x*y))%P
    return {k:v for k,v in o.items() if v}
def add(*L):
    o={}
    for A in L:
        for k,v in A.items(): o[k]=(o.get(k,0)+v)%P
    return {k:v for k,v in o.items() if v}
sc=lambda A,c:{k:v*c%P for k,v in A.items() if v*c%P}
num=lambda v:{0:v%P} if v%P else {}
KM=7; NS=3; c=random.randrange(1,P)
# series in t: list index 0..KM of Grassmann elements
def smul(A,B): 
    o=[{} for _ in range(KM+1)]
    for i,x in enumerate(A):
        if x:
            for j in range(KM+1-i):
                if B[j]: o[i+j]=add(o[i+j],gm(x,B[j]))
    return o
sadd=lambda *L:[add(*[l[i] for l in L]) for i in range(KM+1)]
ssc=lambda A,v:[sc(x,v) for x in A]
dd=lambda A:[sc(x,i) for i,x in enumerate(A)]
zero=lambda:[{} for _ in range(KM+1)]
def shift(A,n): return [{} for _ in range(n)]+A[:KM+1-n]
def ipow(p,q,u):    # (1+u t)^{p}, integer p possibly negative, u Grassmann even
    o=[{} for _ in range(KM+1)]; o[0]={0:1}; b=1; up={0:1}
    for j in range(1,KM+1): b=b*(p-j+1)%P*inv(j)%P; up=gm(up,u); o[j]=sc(up,b)
    return o
def maps(phi,z,x,S,T,ks):
    """x: list of 8 series, S: 8 series, T: 8 elements. returns xhat[k][i], Shat[k][a]"""
    iphi=inv(phi); h=ssc(ipow(-1,1,sc(z,iphi)),iphi)
    gT=[[add(*[sc(T[d],G[i][a][d]) for d in range(8) if G[i][a][d]]) for a in range(8)] for i in range(8)]   # (g^i T)_a
    hx=[smul(h,x[i]) for i in range(8)]
    psi=[sadd(*[[gm(hx[i][n],gT[i][a]) for n in range(KM+1)] for i in range(8)]) for a in range(8)]          # h xslash T
    def Tg(i,Y): return sadd(*[[gm(gT[i][a],Y[a][n]) for n in range(KM+1)] for a in range(8)])
    dS=[dd(S[a]) for a in range(8)]; dpsi=[dd(psi[a]) for a in range(8)]
    A=[shift(Tg(i,dS),1) for i in range(8)]; B=[shift(Tg(i,dpsi),1) for i in range(8)]; C=[shift(Tg(i,psi),1) for i in range(8)]
    Xf=[sadd(x[i],ssc(A[i],c),ssc(B[i],-c*inv(2)),ssc(C[i],-c*inv(2))) for i in range(8)]
    # S third order: -h Int g^i T x2^i
    br=[smul(h,sadd(ssc(A[i],c*inv(2)),ssc(B[i],-c*inv(6)),ssc(C[i],-c*inv(3)))) for i in range(8)]
    Sf=[sadd(S[a],ssc(psi[a],-1),ssc(sadd(*[[gm(br[i][n],gT[i][a]) for n in range(KM+1)] for i in range(8)]),-1)) for a in range(8)]
    u=sc(z,inv(2*phi)); xh={};Sh={}
    for k in ks:
        W=ipow(-k,1,u); xh[k]=[add(*[gm(Xf[i][n],W[k-n]) for n in range(k+1)]) for i in range(8)]
        J=smul(ipow(-k-1,1,u),[{0:1},sc(u,2)]+[{}]*(KM-1)); Sh[k]=[add(*[gm(Sf[a][n],J[k-n]) for n in range(k+1)]) for a in range(8)]
    return xh,Sh
phi=random.randrange(1,P); z0=random.randrange(1,P); tau=-phi*inv(z0)%P
ys={m:[random.randrange(P) for _ in range(8)] for m in (3,4,5)}
# solve x1 with x_perp(tau)^2=0: v=x_perp(tau)/tau null
def sqrtp(n):
    Q=P-1;s=0
    while Q%2==0:Q//=2;s+=1
    zz=next(a for a in range(2,99) if pow(a,(P-1)//2,P)==P-1);m,cc,t,r=s,pow(zz,Q,P),pow(n,Q,P),pow(n,(Q+1)//2,P)
    while t!=1:
        i=0;u=t
        while u!=1:u=u*u%P;i+=1
        b=pow(cc,1<<(m-i-1),P);m,cc,t,r=i,b*b%P,t*b*b%P,r*b%P
    return r
while True:
    v=[random.randrange(P) for _ in range(7)];q=-sum(a*a for a in v)%P
    if pow(q,(P-1)//2,P)==1: v.append(sqrtp(q)); break
x1=[(v[i]-sum(ys[m][i]*pow(tau,m-1,P) for m in ys))%P for i in range(8)]
T=[{1<<(1+a):1} for a in range(8)]; Sg={l:[{1<<(9+8*(l-1)+a):1} for a in range(8)] for l in range(1,NS+1)}; eps={1:1}
kap=[random.randrange(P) for _ in range(8)]
wt=[sum(v[i]*G[i][a][d]*kap[a] for i in range(8) for a in range(8))%P for d in range(8)]            # w~ in 8c
x=[[{} for _ in range(KM+1)] for _ in range(8)]
for i in range(8):
    x[i][1]=num(x1[i])
    for m in ys: x[i][m]=num(ys[m][i])
S=[[{} for _ in range(KM+1)] for _ in range(8)]
for a in range(8):
    for l in Sg: S[a][l]=Sg[l][a]
ks=range(2,KM); base=maps(phi,num(z0),x,S,T,ks)
def run(beta,comp=True,zc=1):
    T2=[add(T[d],sc(eps,wt[d])) for d in range(8)]
    wT=add(*[sc(T[d],wt[d]) for d in range(8)]); z2=add(num(z0),sc(gm(eps,wT),-2*c*zc))
    h=ssc(ipow(-1,1,num(z0*inv(phi))),inv(phi))
    q=[sadd(*[ssc(smul(h,x[i]),sum(G[i][a][d]*wt[d] for d in range(8))) for i in range(8)]) for a in range(8)]     # xslash w~/(phi+zt) * t
    dSs=[shift([{}]+[{}]*KM,0) for _ in range(8)]
    # delta S = xslash_perp w~ t/(phi t+z t^2) = xslash_perp w~/(phi+z t)
    dSs=q
    gw=[[sum(G[i][a][d]*wt[d] for d in range(8))%P for a in range(8)] for i in range(8)]
    gT=[[add(*[sc(T[d],G[i][a][d]) for d in range(8) if G[i][a][d]]) for a in range(8)] for i in range(8)]
    dx=[]
    for i in range(8):
        t1=shift(sadd(*[ssc(dd(S[a]),gw[i][a]) for a in range(8)]),1)
        t2=shift(sadd(*[[gm(dSs[a][n],gT[i][a]) for n in range(KM+1)] for a in range(8)]),1)
        dx.append(ssc(sadd(t1,t2),-c))
    a=[sc(dx[i][2],-inv(z0)) if comp else {} for i in range(8)]
    x2=[];S2=[]
    for i in range(8):
        d=[dict(e) for e in dx[i]]
        d[1]=add(d[1],sc(a[i],phi)); d[2]=add(d[2],sc(a[i],z0))
        if comp: assert not d[2]
        x2.append([add(x[i][n],gm(eps,d[n])) for n in range(KM+1)])
    for s in range(8):
        d=[dict(e) for e in dSs[s]]; assert not d[0]
        d[1]=add(d[1],sc(add(*[gm(a[i],gT[i][s]) for i in range(8)]),beta))
        S2.append([add(S[s][n],gm(eps,d[n])) for n in range(KM+1)])
    new=maps(phi,z2,x2,S2,T2,ks); res=[]
    for A,B,md in ((base[0],new[0],1),(base[1],new[1],2)):
        ok={}
        for k in ks:
            for i in range(8):
                D=add(B[k][i],sc(A[k][i],-1))
                for key in D:
                    if key&1:
                        n=bin(key).count('1')-1
                        ok.setdefault(n,0)
                        if n<=md: ok[n]+=1
                    else: raise SystemExit("bug")
        res.append({n:v for n,v in ok.items() if n<=md})
    return res
if __name__=="__main__":
    print("nonzero residual terms by theta-order [xhat up to 1, Shat up to 2]")
    print(" my rule (S1 shift +aslash T):",run(1)); print(" control: no S1 shift         :",run(0)); print(" control: opposite S1 shift   :",run(-1)); print(" control: dz=0                :",run(1,zc=0))
