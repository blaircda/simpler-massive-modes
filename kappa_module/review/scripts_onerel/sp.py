"""referee's common code: super-polynomials mod p, linear algebra (C++), monomial enumeration, odd/even derivations."""
import ctypes,os,itertools,numpy as np
from collections import defaultdict
from functools import lru_cache
_H=os.path.dirname(os.path.abspath(__file__)); _S=os.path.join(_H,'_build','libnla.so')
if not os.path.exists(_S):
    import subprocess; os.makedirs(os.path.dirname(_S),exist_ok=True); subprocess.run(['g++','-O3','-march=native','-shared','-fPIC',os.path.join(_H,'nla.cpp'),'-o',_S],check=True)
P=1048573; _L=ctypes.CDLL(_S); vp=lambda a:a.ctypes.data_as(ctypes.c_void_p)
def _pack(rows,cols=None):
    ix={c:i for i,c in enumerate(cols)} if cols is not None else {}
    pt=[0]; I=[]; V=[]
    for r in rows:
        n=0
        for k,v in r.items():
            v%=P
            if v:
                if cols is None: I.append(ix.setdefault(k,len(ix)))
                else: I.append(ix[k])
                V.append(v); n+=1
        if n: pt.append(len(I))
    return ix,np.array(pt,np.int64),np.array(I,np.int32),np.array(V,np.int64)
def rank(rows):
    ix,p,i,v=_pack(rows)
    return _L.rk(len(p)-1,len(ix),vp(p),vp(i),vp(v),ctypes.c_int64(P)) if len(p)>1 else 0
def nullspace(rows,cols,maxnull=2000):
    cols=list(cols); ix,p,i,v=_pack(rows,cols); n=len(cols)
    if len(p)==1: return [{c:1} for c in cols]
    r=_L.rk(len(p)-1,n,vp(p),vp(i),vp(v),ctypes.c_int64(P)); k=n-r
    if k==0: return []
    assert k<=maxnull,k
    out=np.zeros((k,n),np.int64); k2=_L.nullsp(len(p)-1,n,vp(p),vp(i),vp(v),ctypes.c_int64(P),vp(out),k); assert k2==k
    return [{cols[j]:int(row[j]) for j in np.nonzero(row)[0]} for row in out]
def osort(od):              # sort a list of odd factors, return (tuple,sign) or None
    od=list(od); s=1
    for i in range(1,len(od)):
        j=i
        while j and od[j-1]>od[j]: od[j-1],od[j]=od[j],od[j-1]; s=-s; j-=1
        if j and od[j-1]==od[j]: return None
    return tuple(od),s
def derive(poly,var,odd):   # var(f)-> list of (coef, evens, odds); derivation of parity odd acting from the left
    out=defaultdict(int)
    for (ev,od),c0 in poly.items():
        for a,g in enumerate(ev):
            if a and ev[a-1]==g: continue
            m=ev.count(g); rest=ev[:a]+ev[a+1:]
            for c,e2,o2 in var(g):
                r=osort(tuple(o2)+od)            # evens commute, new odd factors put in front
                if r: out[(tuple(sorted(rest+tuple(e2))),r[0])]+=c0*m*c*r[1]
        for a,g in enumerate(od):
            sg=(-1)**a if odd else 1
            for c,e2,o2 in var(g):
                r=osort(od[:a]+tuple(o2)+od[a+1:])
                if r: out[(tuple(sorted(ev+tuple(e2))),r[0])]+=c0*sg*c*r[1]
    return {k:v%P for k,v in out.items() if v%P}
def monomials(types,wt,nu,level):   # types: list of (name, weight tuple, nu cost, odd?, minimal mode); returns monomials (ev,od), fields=(name,mode)
    T=types; out=[]
    def content(i,w,n,cur):
        if i==len(T):
            if n==0 and not any(w): yield tuple(cur)
            return
        name,W,c,odd,mn=T[i]; k=0
        while k*c<=n:
            yield from content(i+1,tuple(a-k*b for a,b in zip(w,W)),n-k*c,cur+[(i,k)] if k else cur); k+=1
    @lru_cache(None)
    def parts(k,mn,lv,strict):       # increasing mode lists of length k, total <=lv
        if k==0: return [((),0)]
        o=[]
        for n in range(mn,lv//k+1):
            o+=[((n,)+r,s+n) for r,s in parts(k-1,n+1 if strict else n,lv-n,strict)]
        return o
    for C in content(0,wt,nu,[]):
        mins=[sum(range(T[i][4],T[i][4]+k)) if T[i][3] else k*T[i][4] for i,k in C]
        def rec(j,lv,ev,od,later):
            if j==len(C):
                if lv==0: out.append((tuple(sorted(ev)),tuple(sorted(od))))
                return
            i,k=C[j]; name,_,_,odd,mn=T[i]
            for ms,s in parts(k,mn,lv-(later-mins[j]),odd):
                if j==len(C)-1 and s!=lv: continue
                f=[(name,m) for m in ms]
                rec(j+1,lv-s,ev if odd else ev+f,od+f if odd else od,later-mins[j])
        if sum(mins)<=level: rec(0,level,[],[],sum(mins))
    return out
