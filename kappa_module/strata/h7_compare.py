"""Comparison step: H^7-H^8 of the first bundle, computed from the module, against the strata k>=2, as full Spin(10) characters at a random torus element.
Expected for nu>-4 (STRATA.md sec. 3): sum_Lambda (H^7-H^8) ch V_Lambda = sum_{k>=2} chi^(k).
usage: h7_compare.py file...     output of h7_direct.py (one (E,nu) each) or of ../bundle_check.py (json, all nu; nu>-4 is used)"""
import sys,json,random
from collections import defaultdict
from strata import *
random.seed(7); s=[random.randrange(2,P) for _ in range(5)]
D=defaultdict(dict); skip=defaultdict(int); need={}; ctrl=1
for fn in sys.argv[1:]:
    if fn.endswith('.json'):
        d=json.load(open(fn)); ctrl=d["c"]; assert d["numin2"]<=-7
        for L,nu2,H,c in d["cells"]:
            if nu2>-8: D[(d["E2"],nu2)][tuple(L)]=H
        for L,nu2 in d["skipped"]: skip[(d["E2"],nu2)]+=1
        for nu2 in range(-7,1):
            if (nu2-d["E2"])%2==0: D[(d["E2"],nu2)]
        continue
    for l in open(fn):
        if l.startswith('E2'): E2=int(l.split()[1]); ctrl=int(l.split()[3]); n=int(l.split()[-1])
        elif l.startswith('[['):
            L,nu2,H,c,sq=json.loads(l[:l.rindex(']')+1]); assert sq; D[(E2,nu2)][tuple(L)]=H; need[(E2,nu2)]=n      # parts of one (E,nu) are merged
for k,n in need.items(): skip[k]=n-len(D[k])
tot=bad=0; big=defaultdict(int); S={}
for (E2,nu2),cell in sorted(D.items()):
    q2=E2+nu2; lhs=sum((H[7]-H[8])*weylD5(L,s) for L,H in cell.items() if H[7] or H[8])%P; rhs=0; ks=[]
    for k in range(2,12):
        off=series(k,s[:4],s[4],0)[0]; x=q2-k*nu2
        if x<off: continue
        if k not in S or S[k][0]<x: S[k]=(x,Strata(s,k,x))
        v=S[k][1].val(x,nu2); rhs+=v
        if v: ks.append(k)
    ok=lhs==rhs%P; tot+=1; bad+=not ok
    print(f"E={E2/2} nu={nu2/2} c={ctrl}: cells {len(cell)}, not computed {skip[(E2,nu2)]}; irreps in H^7 {sum(H[7]>0 for H in cell.values())}, in H^8 {sum(H[8]>0 for H in cell.values())}, in H^1..H^6 {sum(any(H[1:7]) for H in cell.values())}; strata k>=2 contributing {ks}; characters agree: {ok}")
print("total (E,nu):",tot,"disagree:",bad)
