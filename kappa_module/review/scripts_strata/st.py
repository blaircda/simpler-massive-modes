"""own check of (ST), irrep by irrep. doubled everything. uses ./eng output only"""
import subprocess,sys,os,itertools
from collections import defaultdict
from functools import lru_cache
def m2(k): return k*k+6*k-7 if k%2 else k*k+6*k-4     # doubled m_k
def run(mode,k,G,vcap=1000):
    fn=f"cache_{mode}_{k}_{G}_{vcap}.txt"
    if not os.path.exists(fn):
        r=subprocess.run(["./eng",mode,str(k),str(G),str(vcap)],capture_output=True,text=True,check=True); open(fn,'w').write(r.stdout)
    T=defaultdict(list)
    for l in open(fn):
        if l[0]=='#': continue
        g,v,a,b,c,d,m=map(int,l.split()); T[g].append((v,(a,b,c,d),m))
    return T
def bott(N2,l):       # doubled, own: returns (sign, Lambda)
    x=N2+8; f=[l[0]+6,l[1]+4,l[2]+2,l[3]]; a=[x]+f
    b=[abs(t) for t in a]
    if len(set(b))<5: return None
    # signed sort: perm sign and sign flips
    o=sorted(range(5),key=lambda i:-b[i]); s=1
    for i in range(5):
        for j in range(i+1,5):
            if o[i]>o[j]: s=-s
    c=[b[i] for i in o]; 
    if sum(t<0 for t in a)%2: c[4]=-c[4]
    return s,tuple(t-r for t,r in zip(c,(8,6,4,2,0)))
def chi(k,T,q2,nu2):
    """chi^(k)_{q,nu}: dict Lambda->int"""
    out=defaultdict(int); D=q2-k*nu2
    for v,l,m in T.get(D,[]):
        N2=nu2-2*v
        if (N2-l[0])%2: continue
        r=bott(N2,l)
        if r: out[r[1]]+=r[0]*m
    return out
def pole(P,q2,nu2):
    """A_{q,nu}: dict Lambda->int, dominant"""
    out=defaultdict(int)
    if nu2<0 or q2<0: return out
    for k,T in P.items():
        for N2 in range(0,nu2+1):
            for v,l,m in T.get(q2-k*N2,[]):
                if 2*v==nu2-N2 and l[0]<=N2 and (l[0]-N2)%2==0: out[(N2,)+l]+=m
    return out
clean=lambda d:{a:b for a,b in d.items() if b}
