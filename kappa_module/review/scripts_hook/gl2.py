"""is f -> Phi_f equivariant under the sl_2 rotating B=4,5?  apply J: psi_{i4}->psi_{i5} to Phi_f of weight (1,1,1;2) and test whether the result is Phi_{f'} for some f' of weight (1,1,1;0)."""
import sys,io,contextlib
from collections import defaultdict
def run(args):
    ns={'__name__':'x'}; sys.argv=['holo.py']+args
    with contextlib.redirect_stdout(io.StringIO()): exec(open('holo.py').read(),ns)
    return ns
a=run('2 2 2 2 2 1'.split()); b=run('2 2 2 0 2 0'.split()); assert a['K']==b['K'],(a['K'],b['K'])
gm=a['gmul']; P=a['P']; rank=a['rank']
def J(poly):
    o=defaultdict(int)
    for (l,ev,od),v in poly.items():
        for i,g in enumerate(od):
            if g[2]==0:
                q=gm(od[:i]+(('p',g[1],1,g[3]),),od[i+1:])
                if q: o[(l,ev,q[0])]+=v*q[1]
    return {k:v%P for k,v in o.items() if v%P}
B=list(b['Phi'].values()); jj=[J(r) for r in a['Phi'].values()]
print("rank Phi(1,1,1;0):",rank(B),"; with J Phi(1,1,1;2) added:",rank(B+jj))
lead=lambda r:{k:v for k,v in r.items() if k[0]==min(x[0] for x in r)}
print("same for leading terms only:",rank([lead(x) for x in b['piv'].values()]),rank([lead(x) for x in b['piv'].values()]+[lead(x) for x in jj]))
