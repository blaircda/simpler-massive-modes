"""Direct tests for Theorem B's proof. Own code.
 1. Nbar_m = N_m/(s,t_1..t_{m-1},t_m)N_m has graded dim prod_{i>m}[i]_q, and N_m has series prod/(1-q)^(m+1)  -> N_m free over R_m.
 2. (*) : nabla-bar on Nbar = N_m/(s,t_1..t_{m-1}) injective: rank in each degree.
 Nbar_m = C[t_m..t_r]/Delta(zeta_i g), i>m, at s=t_a=0 (a<m)."""
import sys, itertools
from collections import defaultdict
P=2147483629
r=int(sys.argv[1]); top=int(sys.argv[2])
def pm(a,b):
    o=defaultdict(int)
    for x,u in a.items():
        for y,v in b.items(): o[tuple(i+j for i,j in zip(x,y))]+=u*v
    return {k:v for k,v in o.items() if v}
def X(i,n): return {tuple(int(j==i) for j in range(n)):1}
def mons(n,d):
    if n==0:
        if d==0: yield ()
        return
    if n==1: yield (d,); return
    for a in range(d+1):
        for m in mons(n-1,d-a): yield (a,)+m
def reduce_(r_,piv):
    r_={k:v%P for k,v in r_.items() if v%P}
    out={}
    while r_:
        c=min(r_)
        if c in piv:
            f=r_[c]
            for k,v in piv[c].items():
                x=(r_.get(k,0)-f*v)%P
                if x: r_[k]=x
                else: r_.pop(k,None)
        else: out[c]=r_.pop(c)
    return out
def addrow(row,piv):
    row={k:v%P for k,v in row.items() if v%P}
    while row:
        c=min(row)
        if c not in piv:
            iv=pow(row[c],P-2,P); piv[c]={k:v*iv%P for k,v in row.items()}; return True
        f=row[c]
        for k,v in piv[c].items():
            x=(row.get(k,0)-f*v)%P
            if x: row[k]=x
            else: row.pop(k,None)
    return False
def gens(m):
    f=[1]
    for i in range(m+1,r+1):
        g=[0]*(len(f)+i-1)
        for a,x in enumerate(f):
            for b in range(i): g[a+b]+=x
        f=g
    return f
def field(i,l,m,mode):
    """W_i(t_l) with variables: mode 'full': (s,t1..tr); 'bar': s=t_a=0 for a<m, variables t_m..t_r; 'pt': also t_m=0, variables t_{m+1}..t_r"""
    if mode=='full': n=r+1; T=lambda a:X(a,n)
    elif mode=='bar': n=r-m+1; T=lambda a: X(a-m,n) if a>=m and a>0 else {}
    else: n=r-m; T=lambda a: X(a-m-1,n) if a>m else {}
    w=T(l)
    fac=dict(T(l))
    for a in [0]+list(range(1,i)):
        t=dict(T(l))
        for k,v in T(a).items(): t[k]=t.get(k,0)-v
        t={k:v for k,v in t.items() if v}; w=pm(w,t)
    return w
def idx(l,m,mode): return {'full':l,'bar':l-m,'pt':l-m-1}[mode]
def Delta(g,i,m,mode,Wc):
    o=defaultdict(int)
    for l in range(i,r+1):
        w=Wc[i,l]; j=idx(l,m,mode)
        for k,v in pm(w,g).items():
            if k[j]: o[k[:j]+(k[j]-1,)+k[j+1:]]+=v*k[j]
    return {k:v for k,v in o.items() if v}
for m in range(r,-1,-1):
    for mode,nv in (('full',r+1),('bar',r-m+1),('pt',r-m)):
        if mode=='bar' and m==0: continue
        if mode=='full' and len(sys.argv)>3: continue
        Wc={(i,l):field(i,l,m,mode) for i in range(max(m,1),r+1) for l in range(i,r+1)} if mode!='pt' else {(i,l):field(i,l,m,mode) for i in range(m+1,r+1) for l in range(i,r+1)}
        g=gens(m); pol={'full':m+1,'bar':1 if m else 0,'pt':0}[mode]
        ser=g+[0]*(top+1); ser=ser[:top+1]
        for _ in range(pol):
            for d in range(1,top+1): ser[d]+=ser[d-1]
        dims=[]; pivs=[]
        for d in range(top+1):
            piv={}
            for i in range(m+1,r+1):
                for h in mons(nv,d-i) if d>=i else ():
                    addrow(Delta({h:1},i,m,mode,Wc),piv)
            n=sum(1 for _ in mons(nv,d)); dims.append(n-len(piv)); pivs.append(piv)
        msg=f"r={r} m={m} {mode}: dims {dims if len(str(dims))<90 else '...'} as predicted {dims==ser}"
        if mode=='bar':
            ok=True
            for d in range(top+1-m):
                # basis of Nbar_d: monomials that are not pivots; images reduced
                piv={}; rk=0; nb=0
                for h in mons(nv,d):
                    if h in pivs[d]: continue
                    nb+=1; im=reduce_(Delta({h:1},m,m,mode,Wc),pivs[d+m]); rk+=addrow(im,piv)
                ok&=(rk==nb)
            msg+=f" | nabla-bar injective in degrees 0..{top-m}: {ok}"
        print(msg,flush=True)
