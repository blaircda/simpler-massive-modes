"""Formulas of the paper, coded from the printed text: eq. (thmC), eq. (thmD) and T_g (sec. 7.4), for every irrep of the
extremal sector up to a given nu.  Output: JSON lists of coefficients.  Reads no data.   usage: formulas.py 2*nu_max QMAX out"""
import sys, json, itertools
from math import comb
from functools import lru_cache
nu2max,Q,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
def mul(a,b):
    r=[0]*(Q+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>Q: break
                r[i+j]+=x*y
    return r
def add(a,b,c=1): return [x+c*y for x,y in zip(a,b)]
def mono(e): return [1 if i==e else 0 for i in range(Q+1)]
ZERO=[0]*(Q+1)
@lru_cache(None)
def poch(n):
    r=mono(0)
    for i in range(1,n+1): r=add(r,[0]*i+r[:Q+1-i],-1) if i<=Q else r
    return r
@lru_cache(None)
def ipoch(n):
    r=mono(0)
    for i in range(1,n+1):
        for j in range(i,Q+1): r[j]+=r[j-i]
    return r
def ratio(n,ms):
    r=poch(n)
    for m in ms: r=mul(r,ipoch(m))
    return r
def sh(a,e): return [0]*e+a[:Q+1-e] if e<=Q else ZERO
def syt_maj(mu):                                         # f^mu(q)=sum_T q^maj(T), by listing standard tableaux
    mu=[x for x in mu if x]; n=sum(mu); r=[0]*(Q+1)
    def rec(sh_,k,prev,maj):                              # rows filled so far; prev=row of k-1; descent k-1 if row(k)>row(k-1)
        if k>n:
            if maj<=Q: r[maj]+=1
            return
        for i in range(len(mu)):
            if sh_[i]<mu[i] and (i==0 or sh_[i-1]>sh_[i]):
                s=list(sh_); s[i]+=1; rec(s,k+1,i,maj+(k-1 if prev is not None and i>prev else 0))
    rec([0]*len(mu),1,None,0); return r
syt=lru_cache(None)(syt_maj)
conj=lambda m:tuple(sum(1 for x in m if x>i) for i in range(max(m) if m else 0))
def Msum(l,m2,weight):                                    # sum over b of weight(r) q^{r+b}[r,b] f^alpha f^beta ; l,m2 doubled
    tot=ZERO
    for b in range(m2,l[2]+1,2):
        al=tuple((x-b)//2 for x in l); a=sum(al); r=a+b; be=conj(((b+m2)//2,(b-m2)//2))
        t=mul(mul(sh(ratio(r,(a,b)),r+b),syt(al)),syt(be)); tot=add(tot,mul(t,weight(r)))
    return tot
def thmC(l,m2): return Msum(l,m2,lambda r:mono(0))
def words(v):                                             # series of words of weight v (doubled) in nabla_A, chi^A : eq. (majwords)
    tot=ZERO                                              # sum m_A e_A + sum b_A (h-e_A) = v ; b=sum b_A
    s=sum(v)                                              # doubled weight sum: 2 sum m +3 b
    for b in range(0,s//3+1):
        if (s-3*b)%2: continue
        for bs in itertools.product(range(b+1),repeat=5):
            if sum(bs)!=b: continue
            ms=[v[A]-b+2*bs[A] for A in range(5)]
            if any(x<0 or x%2 for x in ms): continue
            ms=[x//2 for x in ms]; e=sum(ms)+2*b+sum(comb(x,2) for x in bs)
            if e<=Q: tot=add(tot,sh(ratio(sum(ms)+b,tuple(ms)+bs),e))
    return tot
def perm_sign(p): return (-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
DL=(4,3,2,1,0)
def hwt(w,f):
    tot=ZERO
    for p in itertools.permutations(range(5)):
        v=tuple(w[i]+2*DL[i]-2*DL[p[i]] for i in range(5)); tot=add(tot,f(v),perm_sign(p))
    return tot
wordsc=lru_cache(None)(words)
def thmD(l,m2):                                           # Lambda=(l,m+1,m): w=(l,m+1,-m), doubled
    w=tuple(l)+(m2+2,-m2)
    def wt(r):
        x=ZERO
        for i in range(r+2): x=add(x,mono(3+i)) if 3+i<=Q else x
        return add(x,mono(2*r+5),-1) if 2*r+5<=Q else x
    return add(hwt(w,wordsc),Msum(tuple(x-1 for x in l),m2+1,wt),-1)
def M(n,b):
    if min(n+b)<0: return ZERO
    r=sum(n)+sum(b); return sh(ratio(r,n+b),r+sum(b)+comb(b[0],2)+comb(b[1],2))
@lru_cache(None)
def Tg(w):                                                # eq. (Tg); w doubled
    g2=w[3]+w[4]
    if g2<0 or g2%2: return ZERO
    g=g2//2; tot=ZERO
    for m in itertools.product(range(g+1),repeat=3):
        for j in itertools.product(range(g+1-sum(m)) if sum(m)<=g else (),repeat=2):
            p=g-sum(m)-sum(j)
            if p<0: continue
            pre=sh(mul(mul(mul(ipoch(m[0]),ipoch(m[1])),mul(ipoch(m[2]),ipoch(p))),mul(ipoch(j[0]),ipoch(j[1]))),sum(x*(x+1)//2 for x in m)+sum(j))
            # w - g S = sum (n_i+m_i) e_i + sum (b_B+j_B)(h-e_B); let B4=b4+j4, B5=b5+j5 : comp4: (B5-B4)/2, comp5: (B4-B5)/2, i: n+m+(B4+B5)/2
            W=[w[i]+g for i in range(3)]; c4=w[3]-g; c5=w[4]-g
            assert c4==-c5
            for B4 in range(j[0],W[2]+max(0,1)+c5+1+abs(c4)):
                B5=B4+c4
                if B5<j[1]: continue
                ns=[W[i]-B4-B5-2*m[i] for i in range(3)]
                if min(ns)<0 or ns[0]%2: continue
                tot=add(tot,mul(pre,M(tuple(x//2 for x in ns),(B4-j[0],B5-j[1]))),(-1)**p)
    return tot
res={'C':[],'D':[],'T':[]}
for par in (0,1):
    for l1 in range(par,nu2max+1,2):
        for l2 in range(par,l1+1,2):
            for l3 in range(par,l2+1,2):
                for l4 in range(par,l3+1,2):
                    for l5 in range(-l4,l4+1,2):
                        nu2=l1+l2+l3+l4-l5
                        if nu2>nu2max or nu2<=0: continue
                        L=[l1,l2,l3,l4,l5]; w=(l1,l2,l3,l4,-l5)
                        res['T'].append([L,nu2,hwt(w,Tg)])
                        if l4==l5: res['C'].append([L,nu2,thmC((l1,l2,l3),l4)])
                        if l4==l5+2: res['D'].append([L,nu2,thmD((l1,l2,l3),l5)])
json.dump(res,open(out,'w')); print({k:len(v) for k,v in res.items()})
