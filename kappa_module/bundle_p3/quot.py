"""H^1_*(P^3) of the quotient algebras A/(some generators set to zero), generator types: o=sigma s t O (S_l by number of + signs), q Q z Z (x_n).
usage quot.py EMAX2 seconds spec...   spec like o1O1 or s1  ('' = nothing)"""
import sys,time
from p3lib import *
import p3lib as L
from kappa_module import KETS,neg
def ty(g):
    if g[0]=='y':
        a=[i for i in range(4) if g[2][i]][0]; s=g[2][a]>0
        return ('q' if s else 'Q') if a<3 else ('z' if s else 'Z')
    n=sum(x>0 for x in neg(g[2])[:3]); return {3:'o',2:'s',1:'t',0:'O'}[n]
OR=[tuple(bd.FB[bd.IX[vec(k,1)]]) for k in range(2)]; m0=L.monos
def setq(kill):
    dead=lambda g:(ty(g)+str(g[1])) in kill
    def wrap(fn): return lru_cache(None)(lambda g:[(ny,ne,c) for ny,ne,c in fn(g) if not any(dead(x) for x in ny+ne)])
    L.monos=lambda D,p,w:[m for m in m0(D,p,w) if not any(dead(x) for x in m[0]+m[1])]
    setF(*[(wrap(a),wrap(b)) for a,b in OR])
if __name__=='__main__':
    EM=int(sys.argv[1]); TB=float(sys.argv[2]); t0=time.time()
    for spec in sys.argv[3:]:
        kill={spec[i:i+2] for i in range(0,len(spec),2)} if spec!='-' else set(); out={}
        for e in range(int(__import__("os").environ.get("EMIN","1")),EM+1):
            if time.time()-t0>TB: break
            setE(e); setq(kill); b=h1(stop=False,tlimit=TB-(time.time()-t0))
            if b is None: break
            out[e/2]=[(w,p,d) if h==1 else (w,p,d,h) for w,p,d,h in b]
        print(spec,{e:len(b) for e,b in out.items()},flush=True)
        print("     ",{e:b[:6] for e,b in out.items() if b and len(b)<=6},flush=True)
