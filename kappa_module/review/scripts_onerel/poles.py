"""referee (e): pole sum, own code.
 pole(w): multiplicity series of Lambda (w basis, doubled) from the refined pole formula of PROOF.md sec. 2 restricted to its extremal part (every factor derived by hand from the definition), S_4 Weyl numerator, target-specific.
 Tg(w)  : closed formula of PROOF_ONEREL sec. 5, S_5 Weyl numerator, n_1>=0 only; asserts that the continuation in n_1 vanishes on every negative n_1 met.
 thmD(w): the DISPLAYED formula of Theorem D: Free_w - sum_b (q^3[r+2]-q^{2r+5}) q^{r+b}[r,b] f^alpha f^beta, f^mu from standard tableaux by maj.
usage: poles.py list Q w.. | poles.py all NU2MAX Q [gmin] | poles.py full NU2 NMAX (against sym_match.pole_side = full SO(8) characters, no extremal truncation)"""
import sys,time,itertools,math
import numpy as np
from functools import lru_cache
from collections import defaultdict
sys.path.insert(0,'.')
from model import M as Mdict,pmul,gauss
Q=60
def setQ(q):
    global Q; Q=q
perms=lambda n:[(p,(-1)**sum(p[j]>p[i] for i in range(n) for j in range(i))) for p in itertools.permutations(range(n))]
P4,P5=perms(4),perms(5)
# series in q^{1/2}: arrays of length 2Q+1
def one():
    a=np.zeros(2*Q+1,dtype=object); a[0]=1; return a
def sh(a,e):
    if e==0: return a
    b=np.zeros(2*Q+1,dtype=object)
    if e<=2*Q: b[e:]=a[:2*Q+1-e]
    return b
def mul(a,b):
    if np.count_nonzero(a)>np.count_nonzero(b): a,b=b,a
    o=np.zeros(2*Q+1,dtype=object)
    for i in np.nonzero(a)[0]: o[i:]+=a[i]*b[:2*Q+1-i]
    return o
@lru_cache(None)
def iq(j):
    a=one()
    for n in range(1,j+1):
        for d in range(2*n,2*Q+1): a[d]+=a[d-2*n]
    return a
@lru_cache(None)
def bos(k,j):          # degree-j monomials in modes n>=1, n!=k
    a=sh(iq(j),2*j)
    return a-sh(iq(j-1),2*(j-1)+2*k) if j else a
@lru_cache(None)
def fer(k,j): return sh(iq(j),j*k+j*(j+1))
@lru_cache(None)
def bosmulti(k,t):
    a=one()
    for j in t: a=mul(a,bos(k,j))
    return a
@lru_cache(None)
def fermulti(k,t):
    a=one()
    for j in t: a=mul(a,fer(k,j))
    return a
@lru_cache(None)
def window(k):
    F={(0,)*4:one()}
    def times(F,T):
        o={}
        for w,s in F.items():
            for v,e in T:
                x=tuple(a+b for a,b in zip(w,v)); r=sh(s,e); o[x]=o[x]+r if x in o else r
        return o
    m=1
    while 2*m<k:
        h=k-2*m; F=times(F,[((1,)*4,h)])
        for A,B in itertools.combinations(range(4),2): F=times(F,[((0,)*4,0),(tuple(1 if i in (A,B) else -1 for i in range(4)),h)])
        m+=1
    if k%2==0: F=times(F,[(tuple(2*(i==A) for i in range(4)),0) for A in range(4)]+[(tuple(1-2*(i==A) for i in range(4)),0) for A in range(4)])
    return F
@lru_cache(None)
def Fcoef(k,v):        # coefficient of y^v (doubled) in extremal F_k
    o=np.zeros(2*Q+1,dtype=object)
    for x,s in window(k).items():
        l=tuple(a-b for a,b in zip(v,x)); p=sum(l)
        if p<0 or p%2: continue
        p//=2
        # l = 2a + sum f_A (1-2 delta) ; sum a + sum f = p
        for f in itertools.product(range(p+1),repeat=4):
            F=sum(f)
            if F>p: continue
            a=[l[i]-(F-2*f[i]) for i in range(4)]
            if min(a)<0 or any(z%2 for z in a): continue
            o=o+mul(s,mul(bosmulti(k,tuple(sorted(z//2 for z in a))),fermulti(k,tuple(sorted(f)))))
    return o
def pole(w,ks=None):
    l=w[1:]; rho=(6,4,2,0); o=np.zeros(2*Q+1,dtype=object); p=sum(l)//2
    for k in (ks or range(1,p+2)):
        e=w[0]+(k-1)*(w[0]+2)+2*(k//2)
        if e>2*Q: break
        s=np.zeros(2*Q+1,dtype=object)
        for q,sg in P4: s=s+sg*Fcoef(k,tuple(l[i]+rho[i]-rho[q[i]] for i in range(4)))
        o=o+(-1)**(k-1)*sh(mul(s,iq(k-1)),e)
    assert not o[1::2].any(); return {i:int(c) for i,c in enumerate(o[::2]) if c}
NEG=[0,0]
@lru_cache(None)
def Mser(c):
    a=np.zeros(2*Q+1,dtype=object)
    for k,v in Mdict(c).items():
        if k<=Q: a[2*k]=v
    return a
@lru_cache(None)
def pref(m,j,p):
    a=one()
    for x in m+j+(p,): a=mul(a,iq(x))
    return (-1)**p*sh(a,2*(sum(x*(x+1)//2 for x in m)+sum(j)))
@lru_cache(None)
def Ttor(v):
    g=(v[3]+v[4])//2; o=np.zeros(2*Q+1,dtype=object)
    if g<0: return o
    for t in itertools.product(range(g+1),repeat=5):
        p=g-sum(t)
        if p<0: continue
        m,j=t[:3],t[3:]; J=sum(j)
        u=[v[i]+g-2*m[i]-J for i in range(3)]; b45=(v[3]-g-J+2*j[0],v[4]-g-J+2*j[1])       # = b weight of (h-e4)b4+(h-e5)b5 : (b5-b4, b4-b5)
        assert b45[0]==-b45[1]
        d=b45[1]                                                                                # b4-b5
        for b in range(abs(d),max(u[1],u[2],0)+1,2):
            n=[x-b for x in u]
            if any(x%2 for x in n) or n[1]<0 or n[2]<0: continue
            n=[x//2 for x in n]; b4,b5=(b+d)//2,(b-d)//2
            if n[0]<0:
                NEG[0]+=1; pp=n[1]+n[2]+b
                if not -pp<=n[0]<=-1: NEG[1]+=1          # continuation (q^{n1+1})_{pp} would be non-zero
                continue
            o=o+mul(Mser((n[0],n[1],n[2],b4,b5)),pref(m,j,p))
    return o
def Tg(w):
    rho=(8,6,4,2,0); o=np.zeros(2*Q+1,dtype=object)
    for q,sg in P5: o=o+sg*Ttor(tuple(w[i]+rho[i]-rho[q[i]] for i in range(5)))
    return {i//2:int(c) for i,c in enumerate(o) if c}
def syt_maj(mu):
    mu=[a for a in mu if a]; n=sum(mu); o=defaultdict(int)
    def rec(sh_,m,last,maj):          # remove n, n-1,... : descents i if i+1 in a lower row
        if m==0: o[maj]+=1; return
        for r in range(len(sh_)):
            if sh_[r] and (r==len(sh_)-1 or sh_[r]>sh_[r+1]):
                s=list(sh_); s[r]-=1; rec(tuple(s),m-1,r,maj+((m) if last is not None and last>r else 0))
    rec(tuple(mu),n,None,0) if n else o.__setitem__(0,1); return dict(o)
def qint(n): return {i:1 for i in range(n)}
def Freetor(v):         # words in ten letters by #nabla+2#chi+maj, torus weight v (doubled), g<=1
    g=(v[3]+v[4])//2; o=defaultdict(int)
    if g<0: return o
    # letters: n1..n5, c1..c5 ; weight sum
    def add(cnt,odd):
        ms=tuple(cnt)+tuple(odd); s=sum(cnt)+2*sum(odd)+sum(x*(x-1)//2 for x in odd)
        for k,c in gauss(ms).items(): o[k+s]+=c
    nu2=sum(v)
    for c in itertools.product(range(nu2//3+1),repeat=5):
        C=sum(c)
        if 3*C>nu2: continue
        a=[v[i]-(C-2*c[i]) for i in range(5)]
        if min(a)<0 or any(x%2 for x in a): continue
        add([x//2 for x in a],c)
    return o
def thmD(w):
    rho=(8,6,4,2,0); o=defaultdict(int)
    for q,sg in P5:
        for k,c in Freetor(tuple(w[i]+rho[i]-rho[q[i]] for i in range(5))).items(): o[k]+=sg*c
    L=[w[0]-1,w[1]-1,w[2]-1]; m2=w[3]-1                         # (l1-1/2,..., m+1/2, m+1/2) doubled
    for b in range(m2,L[2]+1,2):
        al=[(x-b)//2 for x in L]; be=((b+m2)//2,(b-m2)//2); beT=[sum(1 for x in be if x>i) for i in range(be[0])]; a=sum(al); r=a+b
        t=pmul(pmul(gauss((a,b)),syt_maj(al)),syt_maj(beT)) if r else {0:1}
        rel=defaultdict(int)
        for i in range(r+2): rel[3+i]+=1
        rel[2*r+5]-=1
        for k,c in pmul(t,dict(rel)).items(): o[k+r+b]-=c
    return {k:v for k,v in sorted(o.items()) if v}
def irreps(NU2,g=None):
    for w1 in range(NU2+1):
        for w2 in range(w1%2,w1+1,2):
            for w3 in range(w1%2,w2+1,2):
                for w4 in range(w1%2,w3+1,2):
                    for w5 in range(-w4,w4+1,2):
                        w=(w1,w2,w3,w4,w5)
                        if sum(w)==NU2 and (g is None or w4+w5==2*g): yield w
if __name__=="__main__":
    t0=time.time(); mode=sys.argv[1]
    if mode=='list':
        setQ(int(sys.argv[2])); a=list(map(int,sys.argv[3:]))
        for z in range(0,len(a),5):
            w=tuple(a[z:z+5]); p,t=pole(w),Tg(w); g=(w[3]+w[4])//2; d=thmD(w) if g==1 else None
            print("w",tuple(x/2 for x in w),"g",g,"nu",sum(w)/2,"pole==T_g",p==t,"thmD" if d is not None else "",(d==p) if d is not None else "","total",sum(p.values()),"min coef",min(p.values(),default=None),"levels",(min(p,default=None),max(p,default=None)),"neg n1 met/outside window",NEG,f"{time.time()-t0:.0f}s",flush=True)
    elif mode=='all':
        NU,q=int(sys.argv[2]),int(sys.argv[3]); setQ(q); g0=int(sys.argv[4]) if len(sys.argv)>4 else 0; lo=int(sys.argv[5]) if len(sys.argv)>5 else 1; st=defaultdict(lambda:[0,0,0,0])
        for n in range(lo,NU+1):
            for w in irreps(n):
                g=(w[3]+w[4])//2
                if g<g0: continue
                p,t=pole(w),Tg(w); s=st[g]; s[0]+=1; s[1]+=p!=t; s[2]+=any(x<0 for x in p.values())
                if g==1: s[3]+=thmD(w)!=p
        print(f"nu {lo/2:g}..{NU/2:g}, n-1<={q}: per g [irreps, pole!=T_g, with negative coefficient, pole!=displayed Theorem D]",dict(st),"negative n1 met / outside the vanishing window",NEG,f"{time.time()-t0:.0f}s")
    else:
        NU,NM=int(sys.argv[2]),int(sys.argv[3]); setQ(NM-1); sys.argv=['x',str(NU),str(NM)]; import sym_match as sm
        A=defaultdict(dict)
        for (n2,L,d),v in sm.pole_side().items():
            if L[0]+L[1]+L[2]+L[3]-L[4]==n2: A[L[:4]+(-L[4],)][d]=v
        bad=0; n=defaultdict(int); al=set()
        for x in range(1,NU+1):
            for w in irreps(x): al.add(w)
        for w in al: g=(w[3]+w[4])//2; n[g]+=1; bad+=A.get(w,{})!=Tg(w)
        print("full pole sum (all SO(8) weights) against T_g: irreps per g",dict(n),"wrong",bad,"entries outside",len(set(A)-al-{(0,)*5}),f"{time.time()-t0:.0f}s")
