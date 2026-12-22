"""Refined pole sum at every nu, levels lo..NM: X_n = x (A_n(x) - x^2 A_{n-1}(x)) against the unitarity-window lift of bbms_lift/.
Reports the gap Delta - b(Lam) (b: Beisert-Bianchi-Morales-Samtleben bound, hep-th/0310292 eq. 2.15) and writes the differences to diff.json.
Verification script.  Usage (from kappa_module/): python3 graded_window_compare.py NM lo diff.json   (NM=18: 25 s)"""
import sys,json,time
from collections import defaultdict
NM=int(sys.argv[1]); lo=int(sys.argv[2]); OUT=sys.argv[3]; sys.argv=['x',str(2*NM-2),str(NM)]
t=time.time(); save={}
import sym_match as sm
A=defaultdict(dict)
for (nu2,L,m),v in sm.pole_side().items(): A[m+1][(L,nu2)]=v
W=json.load(open('../bbms_lift/data/bbms_unitarity_g8.json'))['levels']
b2=lambda L: 2+L[0]+L[1]+L[2]+L[3]-L[4]
for n in range(lo,NM+1):
    X=defaultdict(int)
    for (L,D),c in A[n].items(): X[(L,D+2)]+=c
    for (L,D),c in A[n-1].items(): X[(L,D+6)]-=c
    X={k:v for k,v in X.items() if v}
    w={(tuple(g['ambient2']),g['Delta2']):g['mult'] for g in W[str(n)]['graded']}
    d={k:X.get(k,0)-w.get(k,0) for k in set(X)|set(w) if X.get(k,0)!=w.get(k,0)}
    save[n]=[[list(L),D,c] for (L,D),c in d.items()]
    gaps=[(D-b2(L))/2 for (L,D) in X]
    print(f"n={n}: terms in X_n {len(X)}, gap Delta-b in {min(gaps)}..{max(gaps)}, terms with gap>8: {sum(g>8 for g in gaps)}, differs from window lift in {len(d)} terms, min coefficient of A_n(nu) {min(A[n].values())}  {time.time()-t:.0f}s",flush=True)
json.dump(save,open(OUT,'w'))
