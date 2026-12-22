"""referee (c): Prop. 3 with its S_N-character.  Own code on the field side, any number of flavours: even x^i (odd tangent P^i), odd Y^B (even tangent X^B).
Omega(content) = expressions linear in tangent fields killed by Lie derivatives t^{j+1}d_t (j>=1) and contractions lambda=t^j (j>=0).
All contents (a-partition | b-partition) = all Young subgroups S_mu x S_nu (with sign on the b-part) determine the S_a x S_b character.
Against D(c)=(q sum_s M(c-e_s)-M(c))/(1-q) with M(c)=q^{N+b+sum C(b_s,2)} [N]!/prod [c_s]!.
usage: omega.py maxsec N        all contents with N slots, all levels up to one past the top"""
import sys,time
from sp import *
from model import gauss
def M(a,b):
    if min(a+b,default=0)<0: return {}
    s=sum(a)+2*sum(b)+sum(x*(x-1)//2 for x in b); return {k+s:v for k,v in gauss(a+b).items()}
def D(a,b):
    o=defaultdict(int)
    for i in range(len(a)):
        for k,v in M(a[:i]+(a[i]-1,)+a[i+1:],b).items(): o[k+1]+=v
    for i in range(len(b)):
        for k,v in M(a,b[:i]+(b[i]-1,)+b[i+1:]).items(): o[k+1]+=v
    for k,v in M(a,b).items(): o[k]-=v
    r={}; run=0
    for k in range(min(o),max(o)+1):
        run+=o.get(k,0)
        if run: r[k]=run
    assert run==0; return r
def lie(j):
    def f(g):                                   # every field has weight one: phi_n -> n phi_{n-j}
        t,n=g; mn=2 if t[0]=='y' else 1
        if n-j<mn: return []
        return [(n,((t,n-j),),())] if t[0] in 'xz' else [(n,(),((t,n-j),))]
    return f
def iota(j):
    def f(g):
        t,n=g
        if t[0]=='p' and n-j>=1: return [(n,((('x',t[1]),n-j),),())]
        if t[0]=='z' and n-j>=2: return [(n,(),((('y',t[1]),n-j),))]
        return []
    return f
def omega(a,b,lev,zero=True):
    na,nb=len(a),len(b); m=na+nb+1; e=lambda i,g:tuple(int(k==i) for k in range(m-1))+(g,)
    TY=[(('x',i),e(i,0),1,False,1) for i in range(na)]+[(('p',i),e(i,1),1,True,1) for i in range(na)]+[(('y',i),e(na+i,0),1,True,2) for i in range(nb)]+[(('z',i),e(na+i,1),1,False,1) for i in range(nb)]
    B=monomials(TY,a+b+(1,),sum(a)+sum(b),lev); rows=defaultdict(dict)
    if not B: return 0,0
    ops=[('L',j,lie(j),False) for j in range(1,lev)]+[('i',j,iota(j),True) for j in range(0 if zero else 1,lev)]
    for mo in B:
        for t,j,f,od in ops:
            for k,v in derive({mo:1},f,od).items(): rows[(t,j,k)][mo]=v
    return len(B),len(B)-rank(list(rows.values()))
def parts(n,mx=None):
    if n==0: yield (); return
    for k in range(min(n,mx or n),0,-1):
        for r in parts(n-k,k): yield (k,)+r
if __name__=="__main__":
    TB=float(sys.argv[1]); N=int(sys.argv[2]); t0=time.time(); n=bad=nl=ctl=0; skip=[]; big=0
    for na in range(N+1):
        for a in parts(na):
            for b in parts(N-na):
                d=D(a,b); ok=True
                top=max(max(d,default=0),max(M(a,b)))+1
                for lev in range(1,top+1):
                    if time.time()-t0>TB: skip.append((a,b,lev)); continue
                    s,x=omega(a,b,lev); big=max(big,s); nl+=1; ok&=x==d.get(lev,0)
                    if N<=3: ctl+=omega(a,b,lev,False)[1]!=d.get(lev,0)
                n+=1; bad+=not ok
                if not ok: print("DIFFERENT",a,b,d)
    print(f"Omega, N={N}: contents {n}, (content,level) pairs {nl}, wrong {bad}, control (no iota_0) differs in {ctl}, not computed {len(skip)} {skip[:3]}, largest space {big}  {time.time()-t0:.0f}s")
