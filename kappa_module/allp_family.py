"""Checks for the all-p family lam=(p,0,0,0), nu=N+p (PROOF_ALLP.md).  Reads no data.
 A. coinvariants  C[t_1..t_r] / { sum_i d_i(t_i^(j+1) g) : j>=1 }  : graded dimension against [r]_q!          (mod a prime)
 B. pole sum at this family against q^p([N+p,p]-[N+p,p-1])  (exact, from the k-sum of PROOF.md sec. 2, all p<=PB, N<=NB)
 C. module kappa_module.block against the same closed form
 D. intermediate claims of the proof: graded dimension of N_m = R/sum_{i>m} Delta(R zeta_i), R=C[s,t_1..t_r], against prod_{i>m}[i]_q/(1-q)^(m+1);
    and int_c Delta(g zeta_i) = 0 (i>m), int_c Delta(g zeta_m) = d_m(h_m int_c g) for all regions c and random g  (exact)
Usage: allp_family.py A rmax | B PB NB | C pmin pmax Nextra seconds | D r dmax"""
import sys,itertools,time
from math import comb
P=1048573
def qmul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): c[i+j]+=x*y
    return c
def gauss(n,k):
    """Gaussian binomial as a coefficient list"""
    if k<0 or k>n: return [0]
    row=[[1]]
    for m in range(1,n+1):
        new=[]
        for j in range(min(m,k)+1):
            a=row[j] if j<len(row) and j<=m-1 else [0]; b=[0]*(m-j)+row[j-1] if j>0 else [0]       # [m,j]=[m-1,j]+q^(m-j)[m-1,j-1]
            L=max(len(a),len(b)); new.append([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(L)])
        row=new
    return row[k]
def closed(N,p):
    """list indexed by D"""
    a,b=gauss(N+p,p),gauss(N+p,p-1); L=max(len(a),len(b)); g=lambda x,i:x[i] if i<len(x) else 0
    return [0]*p+[g(a,i)-g(b,i) for i in range(L)]
def modrank(rows):
    piv={}
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        while r:
            c=min(r)
            if c not in piv: iv=pow(r[c],P-2,P); piv[c]={k:v*iv%P for k,v in r.items()}; break
            f=r[c]
            for k,v in piv[c].items():
                x=(r.get(k,0)-f*v)%P
                if x: r[k]=x
                else: r.pop(k,None)
    return len(piv)
def mon(r,d):
    if r==1: yield (d,); return
    for a in range(d+1):
        for m in mon(r-1,d-a): yield (a,)+m
if __name__=="__main__":
    m=sys.argv[1]
    if m=='A':
        for r in range(1,int(sys.argv[2])+1):
            f=[1]
            for j in range(1,r+1): f=qmul(f,[1]*j)
            top=len(f)+1; got=[]
            for d in range(top+1):
                M={x:i for i,x in enumerate(mon(r,d))}; rows=[]
                for j in range(1,d+1):
                    for g in mon(r,d-j): rows.append({M[g[:i]+(g[i]+j,)+g[i+1:]]:g[i]+j+1 for i in range(r)})
                got.append(len(M)-modrank(rows))
            print(f"A. r={r}: graded dimension",got,"= [r]_q!:",got==f+[0]*(top+1-len(f)),"total",sum(got),flush=True)
    if m=='B':
        PB,NB=int(sys.argv[2]),int(sys.argv[3]); bad=tot=0; neg=0
        for p in range(1,PB+1):
            for N in range(p,NB+1):
                c=closed(N,p); G=len(c)+4
                inv=lambda k:[1]+[0]*G if k==0 else None
                def over(a,k):                     # a/(q;q)_k truncated
                    a=(a+[0]*(G+1))[:G+1]
                    for n in range(1,k+1):
                        for d in range(n,G+1): a[d]+=a[d-n]
                    return a
                s=[0]*(G+1)
                for k in range(1,p+2):
                    r=p-k+1; e=(k-1)*(N+1)+k*(k-1)//2      # spinor window: q^(k//2) * q^(sum_{m<k/2} 4(k/2-m)) = q^(k(k-1)/2)
                    assert k*(k-1)//2==k//2+sum(2*(k-2*m_) for m_ in range(1,(k+1)//2))
                    h=over([0]*r+[1],r); h2=over([0]*(k+r-1)+[1],r-1) if r>=1 else [0]*(G+1)
                    t=over([x-y for x,y in zip(h,h2)],k-1)
                    for d in range(G+1-e): s[d+e]+=(-1)**(k-1)*t[d]
                tot+=1; bad+=(s!=(c+[0]*(G+1))[:G+1]); neg+=min(c)<0
        print(f"B. pole sum = q^p([N+p,p]-[N+p,p-1]) for p<={PB}, p<=N<={NB}: cases {tot}, wrong {bad}, with a negative coefficient {neg}")
    if m=='C':
        import kappa_module as km
        p0,p1,NE,TB=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]); t0=time.time()
        for p in range(p0,p1+1):
            for N in range(p,p+NE+1):
                c=closed(N,p); got=[]; sk=0
                for D in range(2*p,len(c)+2):
                    if time.time()-t0>TB: sk+=1; continue
                    got.append(km.block(((2*p,0,0,0),2*N,2*D,p,777))[3])
                w=(c+[0]*4)[2*p:2*p+len(got)]
                print(f"C. p={p} N={N}: D={2*p}..{2*p+len(got)-1} module {got} closed form equal: {got==w} | n up to {2*p+len(got)+N} | skipped {sk}",flush=True)
    if m=='D':
        import random
        from fractions import Fraction as Q
        r,dm=int(sys.argv[2]),int(sys.argv[3])              # polynomials: dict exponent tuple (s,t_1..t_r) -> coefficient
        def pm(a,b):
            o={}
            for x,u in a.items():
                for y,v in b.items():
                    z=tuple(i+j for i,j in zip(x,y)); o[z]=o.get(z,0)+u*v
            return {k:v for k,v in o.items() if v}
        def pa(*L):
            o={}
            for a in L:
                for k,v in a.items(): o[k]=o.get(k,0)+v
            return {k:v for k,v in o.items() if v}
        X=lambda i:{tuple(int(j==i) for j in range(r+1)):1}
        neg_=lambda a:{k:-v for k,v in a.items()}
        def der(a,i): return {k[:i]+(k[i]-1,)+k[i+1:]:v*k[i] for k,v in a.items() if k[i]}
        def W(i,l):                                          # W_i(t_l)=t_l(t_l-s) prod_{a<i}(t_l-t_a)
            w=pm(X(l),pa(X(l),neg_(X(0))))
            for a in range(1,i): w=pm(w,pa(X(l),neg_(X(a))))
            return w
        Wt={(i,l):W(i,l) for i in range(1,r+1) for l in range(i,r+1)}
        Delta=lambda g,i: pa(*[der(pm(Wt[i,l],g),l) for l in range(i,r+1)])
        for mm in range(r,-1,-1):
            f=[1]
            for i in range(mm+1,r+1): f=qmul(f,[1]*i)
            want=[sum(f[a]*comb(d-a+mm,mm) for a in range(min(d,len(f)-1)+1)) for d in range(dm+1)]; got=[]
            for d in range(dm+1):
                M={x:i for i,x in enumerate(mon(r+1,d))}; rows=[]
                for i in range(mm+1,r+1):
                    if d>=i:
                        for g in mon(r+1,d-i): rows.append({M[k]:v for k,v in Delta({g:1},i).items()})
                got.append(len(M)-modrank(rows))
            print(f"D. r={r} m={mm}: graded dimension of N_m, degrees 0..{dm}, as predicted: {got==want}",flush=True)
        def integ(g,l,k):                                    # int_0^{t_k} dt_l , k=0 means s
            o={}
            for e,v in g.items():
                e2=list(e); n=e2[l]+1; e2[l]=0; e2[k]+=n; e2=tuple(e2); o[e2]=o.get(e2,0)+Q(v)/n
            return {k_:v for k_,v in o.items() if v}
        random.seed(1); ok=True; cnt=0
        for _ in range(4):
            g={tuple(random.randrange(3) for _ in range(r+1)):random.randrange(-5,6) for _ in range(4)}; g={k:v for k,v in g.items() if v}
            for mm in range(0,r):
                for c in itertools.product(*[range(0,l) for l in range(mm+1,r+1)]):
                    def I(x):
                        for l in range(r,mm,-1): x=integ(x,l,c[l-mm-1])
                        return x
                    for i in range(mm+1,r+1): ok&=(I(Delta(g,i))=={}); cnt+=1
                    if mm>=1: ok&=(I(Delta(g,mm))==der(pm(Wt[mm,mm],I(g)),mm)); cnt+=1
        print(f"D. r={r}: integral identities over all regions, {cnt} checks: {ok}")
