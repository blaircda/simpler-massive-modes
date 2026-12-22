"""One-variable functions used in PROOF_RANGE.md, exact rationals. V_M = span{1, 1/(k-p-1/2) (3<=2p+1<=M), delta_j (4<=2j<=M)} on k>=2.
(a) t^m / t^2 lies in V_m;  (b) t^(m+1)/(1+2t) / t^2 lies in V_m + C k;  s=t+t^2, coefficients of s^k.
S slots: coefficient of s^k over that of the lead t/(1+2t), as a function of k'=k+1>=2:
(c) S'_l: t^l in V_(l+2);  (d) leftover y_m T: t^(m-1)/(1+2t) in V_m;  (e) T^2 S_l: t^(l+1)/(1+2t) in V_(l+2);
(f) T^3 y_m: (d/ds) t^(m+2)/(1+2t) in V_(m+1) + C k'.  x slot: (g) T S_l: t^(l+1) in V_(l+1)."""
from fractions import Fraction as Q
K=40
def mul(a,b):
    c=[Q(0)]*(K+1)
    for i,x in enumerate(a):
        if x:
            for j in range(K+1-i): c[i+j]+=x*b[j]
    return c
C=[1]
for n in range(K): C.append(C[-1]*2*(2*n+1)//(n+2))
t=[Q(0)]+[Q((-1)**(k-1)*C[k-1]) for k in range(1,K+1)]
pw=[[Q(1)]+[Q(0)]*K]
for m in range(16): pw.append(mul(pw[-1],t))
g=[2*x for x in t]; g[0]=Q(1); gi=[Q(1)]+[Q(0)]*K
for i in range(1,K+1): gi[i]=-sum(g[j]*gi[i-j] for j in range(1,i+1))
def rank(M):
    M=[r[:] for r in M]; r=0
    for c in range(len(M[0])):
        q=next((i for i in range(r,len(M)) if M[i][c]),None)
        if q is None: continue
        M[r],M[q]=M[q],M[r]
        for i in range(r+1,len(M)):
            if M[i][c]: f=M[i][c]/M[r][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        r+=1
    return r
ks=range(2,K+1); ok_a=ok_b=ok_t=True
for m in range(3,14):
    V=[[Q(1)]*len(ks)]+[[1/(Q(k)-p-Q(1,2)) for k in ks] for p in range(1,m) if 2*p+1<=m]+[[Q(k==j) for k in ks] for j in range(2,m) if 2*j<=m]
    fa=[pw[m][k]/pw[2][k] for k in ks]; h=mul(pw[m+1],gi); fb=[h[k]/pw[2][k] for k in ks]; r=rank(V)
    ok_t&=(r==len(V)==m-1); ok_a&=rank(V+[fa])==r; ok_b&=rank(V+[[Q(k) for k in ks]]+[fb])==r+1
    if m==3: h=mul(pw[2],gi); print("lead: t^2/(1+2t) / t^2 = k-1:",all(h[k]/pw[2][k]==k-1 for k in ks)); h=mul(pw[3],gi); print("lead: t^3/(1+2t) / t^2 = -(k-2)/2:",all(h[k]/pw[2][k]==-Q(k-2,2) for k in ks))
print("dim V_m = m-1:",ok_t,"| (a):",ok_a,"| (b):",ok_b," for m=3..13, k<=40")
lead=mul(t,gi); kp=range(2,K)            # k' = k+1, k = k'-1 <= K-2 so that d/ds stays inside the truncation
def VV(M,lin): return [[Q(1)]*len(kp)]+[[1/(Q(k)-p-Q(1,2)) for k in kp] for p in range(1,M) if 2*p+1<=M]+[[Q(k==j) for k in kp] for j in range(2,M) if 2*j<=M]+([[Q(k) for k in kp]] if lin else [])
def inside(f,M,lin=False): B=VV(M,lin); v=[f[k-1]/lead[k-1] for k in kp]; r0=rank(B); return rank(B+[v])==r0
dds=lambda f:[(k+1)*f[k+1] for k in range(K)]+[Q(0)]
print("(c):",all(inside(pw[l],l+2) and not inside(pw[l],l+1) for l in range(1,12)),
      "| (d):",all(inside(mul(pw[m-1],gi),m) for m in range(3,13)),
      "| (e):",all(inside(mul(pw[l+1],gi),l+2) for l in range(1,12)),
      "| (f):",all(inside(dds(mul(pw[m+2],gi)),m+1,True) for m in range(3,13)))
def Vx(M): return [[Q(1)]*len(ks)]+[[1/(Q(k)-p-Q(1,2)) for k in ks] for p in range(1,M) if 2*p+1<=M]+[[Q(k==j) for k in ks] for j in range(2,M) if 2*j<=M]
print("(g):",all(rank(Vx(max(l+1,2))+[[pw[l+1][k]/pw[2][k] for k in ks]])==rank(Vx(max(l+1,2))) for l in range(1,12)))
