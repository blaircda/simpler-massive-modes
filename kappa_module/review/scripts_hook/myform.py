"""own implementation of the formula of Theorem C from its statement: f^mu by enumerating standard tableaux with maj. weights doubled. returns {n-1: mult}"""
from functools import lru_cache
from collections import defaultdict
def pmul(a,b):
    o=defaultdict(int)
    for i,x in a.items():
        for j,y in b.items(): o[i+j]+=x*y
    return dict(o)
@lru_cache(None)
def fmaj(mu):
    """sum_T q^maj(T), SYT of shape mu; descent i if i+1 is in a strictly lower row"""
    mu=tuple(x for x in mu if x); n=sum(mu); out=defaultdict(int)
    @lru_cache(None)
    def go(shape,k,lastrow):          # entries 1..k placed (shape), lastrow = row of k ; returns poly of remaining descents
        if k==n: return {0:1}
        o=defaultdict(int)
        for i in range(len(mu)):
            if shape[i]<mu[i] and (i==0 or shape[i-1]>shape[i]):
                s=shape[:i]+(shape[i]+1,)+shape[i+1:]; w=k if (lastrow is not None and i>lastrow) else 0
                for e,c in go(s,k+1,i).items(): o[e+w]+=c
        return dict(o)
    return go((0,)*len(mu),0,None) if n else {0:1}
@lru_cache(None)
def gbin(n,k):
    if k<0 or k>n: return {}
    if k==0 or k==n: return {0:1}
    o=defaultdict(int)
    for e,c in gbin(n-1,k-1).items(): o[e]+=c
    for e,c in gbin(n-1,k).items(): o[e+k]+=c
    return dict(o)
def conj(mu): return tuple(sum(1 for x in mu if x>i) for i in range(mu[0])) if mu and mu[0] else ()
def thmC(l1,l2,l3,m):
    out=defaultdict(int)
    for b2 in range(m,l3+1,2):        # b2=b (doubled weights: b/2 in units of 1/2 = b2) ; b=2m,2m+2..2l3 -> b in doubled weights m..l3 step 2
        b=b2; al=tuple((x-b)//2 for x in (l1,l2,l3)); a=sum(al); be=conj(((b+m)//2,(b-m)//2))
        t=pmul(pmul(gbin(a+b,b),fmaj(al)),fmaj(be))
        for e,c in t.items(): out[e+a+2*b]+=c
    return {k:v for k,v in out.items() if v}
if __name__=="__main__":
    import sys; sys.path.insert(0,'../..')
    from hook_formula import hook,family
    n=0
    for nu2 in range(0,21):
        for L in family(nu2):
            n+=1; assert hook(L)==thmC(*L[:4]),(L,hook(L),thmC(*L[:4]))
    print("own formula = hook_formula.hook on",n,"irreps, nu<=10")
