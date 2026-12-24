import sys,json
from st import *
files=sys.argv[1:]; cells=defaultdict(dict)
for f in files:
    E2=None
    for l in open(f):
        if l.startswith('E2'): E2=int(l.split()[1])
        elif l.startswith('[['): L,nu2,H,c=json.loads(l); cells[(E2,nu2)][tuple(L)]=(H,c)
Em=max(k[0] for k in cells); lo=min(k[1] for k in cells)
S={}
def strat(k,E2,nu2):
    D=E2+nu2-k*nu2
    if D<m2(k): return {}
    G=D-m2(k)
    if k not in S or S[k][0]<G: S[k]=(G,run("strata",k,G))
    return clean(chi(k,S[k][1],E2+nu2,nu2))
# precompute max G
for k in range(1,9):
    G=max(E2+nu2-k*nu2-m2(k) for E2,nu2 in cells)
    if G>=0: S[k]=(G,run("strata",k,G))
stat=defaultdict(int); Pm={}
for (E2,nu2),cl in sorted(cells.items()):
    x={k:strat(k,E2,nu2) for k in range(1,9)}
    allL=set(cl); 
    for k in range(2,9): allL|=set(x[k])
    q2=E2+nu2; stat['pairs']+=1
    if any(x[k] for k in range(2,9)): stat['pairs with stratum>=2']+=1
    a={}
    if nu2>0:
        if not Pm:
            Q=max(e+n for e,n in cells)//2
            for k in range(1,60):
                g=2*Em  # excess-bounded: use q cap = needed only for k with excess (k//2)<=E
                if 2*(k//2)>Em: break
                g=2*Q-2*(k-1+k//2)
                if g<0: break
                Pm[k]=run("pole",k,min(g,34),Q)
        a=clean(pole(Pm,q2,nu2)) if q2<=34 else None
    for L in allL:
        H,c=cl.get(L,([None]*9,[0]*9))
        if H[0] is None: H=[0]*9   # no c_i>=1 for L: H^i=0
        s={k:x[k].get(L,0) for k in x}
        stat['cells']+=1
        if any(H[1:7]): stat['H1..6 nonzero']+=1; print("H1-6",E2,nu2,L,H)
        if H[7]-H[8]!=sum(s[k] for k in range(2,9)): stat['H7-H8 != sum']+=1; print("diff",E2,nu2,L,H,s)
        if H[7]!=s[2]: stat['H7 != chi2']+=1; stat.setdefault('ex27',(E2,nu2,L,H,s))
        if H[8]!=-s[3]: stat['H8 != -chi3']+=1
        if H[7] and H[8]: stat['both H7,H8']+=1
        if a is not None and nu2>0 and L in cl:
            if H[0]!=a.get(L,0): stat['H0!=A']+=1; print("H0",E2,nu2,L,H,a.get(L,0))
            else: stat['H0=A']+=1
        if nu2<0 and H[0]: stat['H0 neg nu']+=1
print(dict(stat))
