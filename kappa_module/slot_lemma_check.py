"""Lemma I / I+ of PROOF_RANGE.md, exact mod-p ranks.  Slots: x (mode k>=2) or S (k'=k+1>=2); sum of k = D+e/2.
Coordinates: X(s)=X(t(s)), s=t+t^2 (u normalised), lead of an x slot = t^2 (level 1), x_m -> t^m (level m>=3),
lead of an S slot = t/(1+2t) (level 1), S_l -> t^l (level l+1).  Functions are divided by the lead.
Lemma I : products with >=1 lead and level r<=D/2 are linearly independent on the simplex.
Lemma I+: still independent after adding (k_i-k_i')g for lead slots i,i' of g."""
import itertools, sys
P=2147483629
inv=lambda a:pow(a%P,P-2,P)
KM=40
def ser_mul(a,b):
    c=[0]*(KM+1)
    for i,x in enumerate(a):
        if x:
            for j in range(KM+1-i): c[i+j]=(c[i+j]+x*b[j])%P
    return c
t=[0]*(KM+1); t[1]=1                      # t = s - t^2
for _ in range(KM): q=ser_mul(t,t); t=[((1 if i==1 else 0)-q[i])%P for i in range(KM+1)]
pw=[[1]+[0]*KM]
for m in range(KM): pw.append(ser_mul(pw[-1],t))
g=[(2*x)%P for x in t]; g[0]=1            # 1+2t ; inverse series
gi=[1]+[0]*KM
for i in range(1,KM+1): gi[i]=(-sum(g[j]*gi[i-j] for j in range(1,i+1)))%P
leadS=ser_mul(t,gi)
def fx(l,k): return 1 if l==1 else pw[l][k]*inv(pw[2][k])%P           # level l
def fS(l,k): return 1 if l==1 else pw[l-1][k-1]*inv(leadS[k-1])%P     # k=k'
def rank(M):
    M=[r[:] for r in M]; r=0
    for c in range(len(M[0]) if M else 0):
        q=next((i for i in range(r,len(M)) if M[i][c]),None)
        if q is None: continue
        M[r],M[q]=M[q],M[r]; iv=inv(M[r][c]); R=[v*iv%P for v in M[r]]; M[r]=R
        for i in range(r+1,len(M)):
            f=M[i][c]
            if f: M[i]=[(a-f*b)%P for a,b in zip(M[i],R)]
        r+=1
    return r
def comps(n,d):
    if d==1:
        if n>=2: yield (n,)
        return
    for a in range(2,n-2*(d-1)+1):
        for r in comps(n-a,d-1): yield (a,)+r
def test(dx,e,Dt,slack=0):
    """Dt=D+e/2 (integer); level bound r<=D/2+slack"""
    d=dx+e; twoD=2*Dt-e; R=(twoD+4*slack)//4
    pts=list(comps(Dt,d)); lv=[[1]+list(range(3,R+1))]*dx+[[1]+list(range(2,R+1))]*e
    fn=[g for g in itertools.product(*lv) if sum(g)<=R and 1 in g]
    if not fn or not pts: return None
    rows=[];ext=[]
    for g in fn:
        v=[1]*len(pts)
        for i,l in enumerate(g):
            if l>1: f=fx if i<dx else fS; v=[a*f(l,p[i])%P for a,p in zip(v,pts)]
        rows.append(v); B=[i for i,l in enumerate(g) if l==1]
        for i in B[1:]: ext.append([a*(p[i]-p[B[0]])%P for a,p in zip(v,pts)])
    r0=rank(rows); r1=rank(rows+ext) if len(rows)+len(ext)<=700 else None
    return len(pts),len(rows),r0,len(rows)+len(ext),r1
if __name__=="__main__":
    dmin,dmax,Dmax=map(int,sys.argv[1:4]); bad0=bad1=n0=n1=0; fail_out=0
    for d in range(dmin,dmax+1):
        for e in range(d+1):
            for Dt in range(2*d,Dmax+1):
                r=test(d-e,e,Dt)
                if r is None: continue
                n0+=1; bad0+=r[1]!=r[2]
                if r[1]!=r[2]: print("Lemma I FAILS d,e,Dt",d,e,Dt,r)
                if r[4] is not None:
                    n1+=1; bad1+=r[3]!=r[4]
                    if r[3]!=r[4]: print("Lemma I+ FAILS d,e,Dt",d,e,Dt,r)
                r2=test(d-e,e,Dt,1)
                if r2: fail_out+=r2[1]!=r2[2]
    print(f"d={dmin}..{dmax}, sum k<={Dmax}: Lemma I {n0-bad0}/{n0} ok, Lemma I+ {n1-bad1}/{n1} ok; one level beyond the range Lemma I fails in {fail_out} cases")
