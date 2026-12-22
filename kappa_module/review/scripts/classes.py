"""Lemma B function classes, exact rationals, own implementation. s=t+t^2, phi=1, z=2, k'=k+1 in S slots."""
from fractions import Fraction as F
K=26
def mul(a,b):
    o=[F(0)]*(K+2)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j<=K+1: o[i+j]+=x*y
    return o
t=[F(0)]*(K+2); t[1]=F(1)
for _ in range(K+2): q=mul(t,t); t=[(F(1) if i==1 else F(0))-q[i] for i in range(K+2)]
one=[F(1)]+[F(0)]*(K+1); pw=[one]
for m in range(16): pw.append(mul(pw[-1],t))
g=[2*a for a in t]; g[0]+=1; h=[F(1)]+[F(0)]*(K+1)
for i in range(1,K+2): h[i]=-sum(g[j]*h[i-j] for j in range(1,i+1))
h2=mul(h,h)
def dt(m,withh):          # t d/dt of t^m (withh=0) or h t^m (withh=1), as series in s
    if not withh: return [m*a for a in pw[m]]
    return [m*a-2*b for a,b in zip(mul(pw[m],h),mul(pw[m+1],h2))]
L=lambda *A:[sum(x) for x in zip(*A)]; S=lambda A,c:[c*a for a in A]
def solve(basis,f):       # coordinates of f in basis or None
    n=len(basis); rows=[[b[i] for b in basis]+[f[i]] for i in range(len(f))]; r=0; piv=[]
    for c in range(n):
        q=next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if q is None: return 'dep'
        rows[r],rows[q]=rows[q],rows[r]; iv=1/rows[r][c]; rows[r]=[a*iv for a in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]: f0=rows[i][c]; rows[i]=[a-f0*b for a,b in zip(rows[i],rows[r])]
        r+=1
    if any(rw[n] for rw in rows[r:]): return None
    return [rows[i][n] for i in range(n)]
ks=list(range(2,K+1))
def V(M,typ,lin):
    B=[('1',1,[F(1)]*len(ks))]
    for p in range(1,M):
        if 2*p+1<=M: B.append((f'e{p}',2*p+1 if typ=='x' else 2*p,[1/(F(k)-p-F(1,2)) for k in ks]))
    for j in range(2,M):
        if 2*j<=M: B.append((f'd{j}',2*j if typ=='x' else 2*j-1,[F(int(k==j)) for k in ks]))
    if lin: B.append(('k',0,[F(k) for k in ks]))
    return B
leadx=pw[2]; leadS=mul(t,h)
xs=lambda W:[W[k]/leadx[k] for k in ks]; ss=lambda W:[W[k-1]/leadS[k-1] for k in ks]
def rep(name,f,M,typ,lin,lev,top):
    B=V(M,typ,lin); c=solve([b[2] for b in B],f)
    if c is None or c=='dep': print("FAIL",name,c); return False
    mx=max([b[1] for b,x in zip(B,c) if x]+[0]); ok=mx<=lev and (mx==lev if top else True)
    if not ok: print("LEVEL?",name,"max function level",mx,"variable level",lev)
    return ok
ok=True
for m in range(3,13):
    ok&=rep(f"x: y_{m}",xs(pw[m]),m,'x',0,m,True)
    # x slot theta^2 : T g y_m T : c(m-1)/(m z) t^m - (c/2) t^{m+1} h  (integrated one-form)
    ok&=rep(f"x: TT y_{m}",xs(L(S(pw[m],F(m-1,2*m)),S(mul(pw[m+1],h),-F(1,2)))),m,'x',1,m,False)
    # S slot theta^1 : leftover yslash_m T, coefficient t^{m-1} h/2
    ok&=rep(f"S: yT_{m}",ss(S(mul(pw[m-1],h),F(1,2))),m,'S',0,m-1,False)
    # S slot theta^3 : -h t [ (c/2)(m-1)t^{m-1}/z - (c/6) t d/dt(h t^m) - (c/3) h t^m ]
    br=L(S(pw[m-1],F(m-1,4)),S(dt(m,1),-F(1,6)),S(mul(pw[m],h),-F(1,3)))
    ok&=rep(f"S: TTT y_{m}",ss(S(mul(mul(br,t),h),-1)),m+1,'S',1,m,False)
for l in range(1,13):
    ok&=rep(f"S: S'_{l}",ss(pw[l]),l+2,'S',0,l+1,True)
    ok&=rep(f"x: T S_{l}",xs(S(pw[l+1],F(l,l+1))),l+1,'x',0,l+1,False)
    ok&=rep(f"S: TT S_{l}",ss(S(mul(pw[l+1],h),-F(l,2))),l+2,'S',0,l+1,False)
print("all classes as claimed (m,l up to 12, k up to",K,"):",ok)
