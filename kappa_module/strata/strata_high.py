"""No pole-sum data read.  F_nu(q,t)=sum_k chi^(k): (1) polynomial in q? (2) F_{-4-nu}(q,t)=q^-3 F_nu(1/q,1/t)? (3) F_nu(1,t)=ch U(L)_nu^* ?
usage: strata_high.py numax2 QM seed numin2 step2   (doubled nu).  U(L) from 1/(1-10u-16u^{3/2}+16u^{5/2}+10u^3-u^4), SYM.md."""
import sys,random,time
from strata import *
NU2=int(sys.argv[1]); QM=int(sys.argv[2]); random.seed(int(sys.argv[3])); t0=time.time()
s5=[random.randrange(2,P) for _ in range(5)]; si=[inv(x) for x in s5]
def F(s,nu2,qs,cache={}):
    """list of coefficients of q^a, a in range(*qs)"""
    out=[0]*(qs[1]-qs[0]); used=[]
    for k in range(1,40):
        key=(s[0],k)
        DM=2*(qs[1]-1)-k*nu2
        off=series(k,s[:4],s[4],0)[0]
        if DM<off: 
            if k>2 and DM+100<off-20*k: break
            continue
        if key not in cache or cache[key][0]<DM: cache[key]=(DM,Strata(s,k,DM))
        S=cache[key][1]; used.append(k)
        for a in range(qs[0],qs[1]):
            out[a-qs[0]]=(out[a-qs[0]]+S.val(2*a-k*nu2,nu2))%P
    return out,used
# U(L): 1/(1-10u-16u^{3/2}+16'u^{5/2}+10u^3-u^4), fermions counted with +
def spin(s,ch):
    import itertools
    r=0
    for e in itertools.product((1,-1),repeat=5):
        if (e.count(-1)%2==0)==(ch==1):
            m=1
            for x,y in zip(s,e): m=m*(x if y>0 else inv(x))%P
            r+=m
    return r%P
V=sum(x*x+inv(x*x) for x in s5)%P
def U(a,b):
    c={2:V,3:a,5:-b,6:-V,8:1}; u=[1]
    for n in range(1,NU2+1): u.append(sum(c[d]*u[n-d] for d in c if d<=n)%P)
    return u
U1=U(spin(s5,1),spin(s5,-1)); U2=U(spin(s5,-1),spin(s5,1))
for nu2 in range(int(sys.argv[4]),NU2+1,int(sys.argv[5])):
    f,ks=F(s5,nu2,(0,QM)); nz=[a for a,x in enumerate(f) if x]
    if not nz: print("nu",nu2/2,"zero; U",U1[nu2],U2[nu2]); continue
    top=nz[-1]; tot=sum(f)%P
    g,k2=F(si,-8-nu2,(-3-top-6,-3-nz[0]+7))      # dual side at t^-1
    lo=-3-top-6
    dual=all(g[a-lo]==(f[-3-a] if 0<=-3-a<QM else 0) for a in range(lo,-3-nz[0]+7))
    print(f"nu={nu2/2}: q-support {nz[0]}..{top} (searched to {QM-1}), strata {len(ks)}; duality {dual} (strata {len(k2)}); q=1 equals U(L): {tot==U1[nu2]}, other chirality {tot==U2[nu2]}  {time.time()-t0:.0f}s",flush=True)
