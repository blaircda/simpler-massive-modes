"""Exact rational arithmetic: dim H_n(N;lam) for N<=5/2, n<=3N+3 (the cases where Z can have a zero eigenvalue). Reads no data. Usage: low_N_exact.py out.json procs"""
import sys, json
from fractions import Fraction
import kappa_module as km
class NoMod:
    def __rmod__(self,x): return x
km.P=NoMod(); km.inv=lambda a:Fraction(1,a)
def rank(rows):
    rows=[dict(r) for r in rows if r]; piv={}
    for r in rows:
        while r:
            c=min(r)
            if c not in piv: v=r[c]; piv[c]={k:Fraction(x)/v for k,x in r.items()}; break
            f=r[c]
            for k,x in piv[c].items():
                y=r.get(k,0)-f*x
                if y: r[k]=y
                else: r.pop(k,None)
    return len(piv)
def one(a):
    n,N2,lam=a; D2=2*n-2-N2
    if D2==0: return [n,N2,list(lam),int(lam==(0,0,0,0))]
    tot=0
    for p0 in range(1,D2//3+1):
        B=km.monos(D2,p0,lam)
        if not B: continue
        R=[]
        for k in range(4): o=km.raise_ops(k); R+=km.build(B,[km.apply(m,*o) for m in B])
        p=(N2-lam[0])//2+1; dy,de=km.F_ops(1,p>1)
        if p==1: pl=[km.apply(m,dy,de) for m in B]
        else:
            pl=[{m:1} for m in B]
            for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
        tot+=len(B)-rank(R+km.build(B,pl))
    return [n,N2,list(lam),tot]
if __name__=="__main__":
    from multiprocessing import Pool
    J=[(n,N2,lam) for N2 in range(6) for n in range(1,(3*N2+6)//2+1) for M,lam in km.jobs_for("all",n,1)[0] if M==N2 and 2*n-2>=N2]
    J.sort(key=lambda j:-(2*j[0]-j[1]))
    with Pool(int(sys.argv[2])) as P: out=sorted(x for x in P.imap_unordered(one,J) if x[3])
    json.dump(out,open(sys.argv[1],"w")); print("classes tested",len(J),"nonzero",len(out))
