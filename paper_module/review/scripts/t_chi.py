"""A_{E,nu} = chi_{E,nu} irrep by irrep, my own code.  For each E<=Emax: every dominant Lam with N<E+1 and every 0<nu<=2E+5 (beyond that
Lemma 8.3 says both sides are the k=1 term or zero; I test N in [E,E+1] and nu up to 2E+5 as a check of the lemma).
usage: t_chi.py 2*Emax ; prints per E: classes, mismatches with nu>max(0,E-6), and the largest nu at which A or a pole term k>=2 is non-zero"""
from excess import *
import sys,time
E2m=int(sys.argv[1]); t=time.time(); R=fibre_irreps(E2m); print("fibre %.0fs"%(time.time()-t),flush=True)
A=pole_terms(E2m,2*E2m+10); print("poles %.0fs"%(time.time()-t),flush=True)
def doms(N2):
    for l in itertools.product(range(N2%2,N2+1,2),repeat=3):
        if l[0]>=l[1]>=l[2]:
            for s in range(-l[2],l[2]+1,2): yield (N2,)+l+(s,)
for e in range(E2m+1):
    nz=bad=badlow=0; first=[]; trivial=0; mxn=0; maxk1=0
    for N2 in range(0,e+3):
        for L in doms(N2):
            for nu2 in range(1,2*e+11):
                c=cvec(L,nu2,R[e]); chi=sum((-1)**i*x for i,x in enumerate(c)); a=A.get((e,nu2,L),0)
                if chi or a or any(c):
                    nz+=1
                    if chi!=a:
                        if nu2>max(0,e-12): bad+=1; first.append((L,nu2,chi,a))
                        else: badlow+=1
                    if N2>=e and (any(c[1:]) or a!=c[0]): trivial+=1
                    if N2<e: mxn=max(mxn,(e+nu2)//2+1)
    print(f"E={e/2}: cells with A, chi or some c_i non-zero {nz}; A!=chi at nu>max(0,E-6): {bad} {first[:3]}; at 0<nu<=E-6: {badlow}; violations of the N>=E statement {trivial}; largest n with N<E and something non-zero {mxn} (bound n<3E+5={1.5*e+5})",flush=True)
print("%.0fs"%(time.time()-t))
