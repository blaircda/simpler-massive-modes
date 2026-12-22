"""Author's two-slot model vs the same model with y_m slot functions in free coordinates on the stratum (v = x_perp(tau)/tau,
x_1 = v - sum_m y_m tau^{m-1}), for the 40 blocks of two_variable_test.py.  Only the xS-8c and xx-singlet rows change
(xx-28 rows are antisymmetric, so the constant shift cancels; S-slot functions do not involve x_1).
Also variant (ii): author's rows, but the Gamma_{3,2} functional must also kill the lead-lead function 1 (PROOF_RANGE §5 item 2:
'kills every product with a lead')."""
import sys
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
from two_slot_check import sector, fx, fS, rank
from rows8c import Lx, LS, Sl, Ym, cx
from fractions import Fraction as Q
mod={}
for line in open('/home/chris/Programming/Projects/simpler-massive-modes/kappa_module/results/two_variable_test.txt').readlines()[1:]:
    c=[x.strip() for x in line.split('|')]
    mod[(c[0],float(c[1]),float(c[2]))]=int(c[3])
def xs8c(N2,D2,variant):
    K=(D2+1)//2; R=(D2-N2-2)//2; pts=[(kx,K-kx) for kx in range(2,K-1)]   # (k_x, k')
    vS=[[fS(l,kp) for kx,kp in pts] for l in range(2,R)]
    ell=[Q(-3*(kx-1)+(kp-2)) for kx,kp in pts]
    if variant=='v':
        A=[[Ym(m,kx)/Lx(kx) for kx,kp in pts] for m in range(3,R)]
        T=[r for r in vS+A+[ell] if any(r)]; return len(pts)-rank(T)
    A=[[fx(m,kx) for kx,kp in pts] for m in range(3,R)]
    lead=[r for r in vS+A if any(r)]; one=[Q(1)]*len(pts)
    r1=rank(lead) if lead else 0
    extra = 1 if rank(lead+[one]+[ell])>rank(lead+[one]) else 0
    return len(pts)-(r1+extra)
def xxs(N2,D2):
    K=D2//2; R=(D2-N2-2)//2; pts=[(k,K-k) for k in range(2,K-1)]
    sym=lambda F:[F(a,b)+F(b,a) for a,b in pts]
    T=[sym(lambda a,b,m=m:Ym(m,a)/Lx(a)) for m in range(3,R)]
    B=[sym(lambda a,b,j=j:Q(a==j)) for j in range(2,K-1)]; dim=rank(B)
    T=[t for t in T if any(t)]
    return dim-(rank(T) if T else 0)
CASES=[('8c',(7,9)),('singlet',(6,8)),('28',(6,8))]
print("class | N | D-2N | module | author model | corrected (v coords) | variant (ii)")
bad={'a':0,'v':0,'ii':0}
for lab,Ns in CASES:
    for N2 in Ns:
        for D2 in range(2*N2+2+N2%2,2*N2+15,2):
            m=mod[(lab,N2/2,(D2-2*N2)/2)]
            if lab=='8c':
                a=sector('xS 8c',(D2+1)//2,(D2-N2-2)//2); a=a[1]-(a[0]-a[2]); v=xs8c(N2,D2,'v'); ii=xs8c(N2,D2,'ii')
            elif lab=='singlet':
                s=[sector(n,(D2+e)//2,(D2-N2-2)//2) for n,e in (('xx singlet',0),('SS singlet',2))]
                a=sum(x[1]-(x[0]-x[2]) for x in s); v=xxs(N2,D2)+(s[1][1]-(s[1][0]-s[1][2])); ii=a
            else:
                s=[sector(n,(D2+e)//2,(D2-N2-2)//2) for n,e in (('xx 28',0),('SS 28',2))]
                a=sum(x[1]-(x[0]-x[2]) for x in s); v=a; ii=a
            bad['a']+=a!=m; bad['v']+=v!=m; bad['ii']+=ii!=m
            print(f"{lab:7s} | {N2/2:g} | {(D2-2*N2)/2:g} | {m} | {a} | {v} | {ii}", "" if a==v==ii==m else "<-")
print("mismatches with module:",bad)
