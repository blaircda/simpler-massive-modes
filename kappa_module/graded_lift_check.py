"""Is the nu-refined pole sum a Delta-graded lift in the sense of Beisert-Bianchi-Morales-Samtleben (bbms_lift/STATUS.md)?
Test, level by level:   phi( x (A_n(x) - x^2 A_{n-1}(x)) ) = r_n(x),   phi: V_Lam x^Delta -> x^Delta Res_{SO(8) x SO(2)_J} V_Lam at y = 1/x.
A_n(x) = sum A(N;lam;p) V_(N,lam) x^(N+p) from results/refined_poles_n12.json (pole formula, PROOF.md sec. 2).
r_n(x) = light-cone chiral Fock space at level n over 8_v+8_s, graded by oscillator number (bbms_lift/graded.py).
Verification script: compares two stored/independent sides, derives nothing.
Control: the same with the other chirality for the spinor classes, and with x^2 replaced by x or 1.
Usage: bin/sage-run kappa_module/graded_lift_check.py nmin nmax out"""
import sys,os,json
from collections import defaultdict
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','bbms_lift'))
from graded import levels_data,phi
n0,n1,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
A=defaultdict(dict)
for n,N2,l,p,m in json.load(open(os.path.join(H,'results','refined_poles_n12.json'))): A[n][((N2,)+tuple(l),N2+2*p)]=m
def image(X):
    o=defaultdict(int)
    for (L,D2),c in X.items():
        if c:
            for k,m in phi(L,D2).items(): o[k]+=c*m
    return {k:v for k,v in o.items() if v}
def X(n,shift=4,flip=False):
    o=defaultdict(int)
    f=(lambda L:L[:4]+(-L[4],)) if flip else (lambda L:L)
    for (L,D),c in A[n].items(): o[(f(L),D+2)]+=c
    for (L,D),c in A.get(n-1,{}).items(): o[(f(L),D+2+shift)]-=c
    return o
r,R9,T=levels_data(n1)
def tgt(n):
    o={}
    for nu,a in r[n].items():
        for i,v in enumerate(a[:T.size]):
            if v: o[(nu,tuple(int(z) for z in T.W[i]))]=int(v)
    return o
if __name__=="__main__":
    fh=open(out,'w')
    for n in range(n0,n1+1):
        t=tgt(n); im=image(X(n)); 
        s=f"n={n}: (nu, SO(8) weight) entries in r_n(x) {len(t)}; graded lift exact: {im==t}; controls exact: flipped chirality {image(X(n,4,True))==t}, x instead of x^2 {image(X(n,2))==t}, 1 instead of x^2 {image(X(n,0))==t}"
        print(s,file=fh); print(s,flush=True)
