"""s-grouping of the residue expansion for an edge class (delta = 0):
G_0(l,nu) = sum_{s>=0} (-1)^s (1-q^(s+1)) P_s,  P_s = sum_k q^((2k+s) l + k - 1) [chi_nu] pi |b_{k,s}|."""
import sys, numpy as np, residue, so6ser as S
G=int(sys.argv[1]); l2=int(sys.argv[2]); nus=eval(sys.argv[3])
Rz=residue.Residues(G)
proj="spinor" if l2%2 else "tensor"
P={}
for s in range(0,G+1):
    acc=np.zeros(G+1,dtype=object)
    for k in range(1,G+1):
        m=2*k+s
        sh=m*l2+2*(k-1)          # doubled
        if sh>G: break
        F=Rz.b(m,k)
        F=S.spinor_part(Rz.ring,F) if proj=="spinor" else S.tensor_part(Rz.ring,F)
        c=sum(S.irr_mult(Rz.ring,F,nu) for nu in nus)
        c=np.array([int(x) for x in c],dtype=object)*(-1)**s   # |b|
        assert all(x>=0 for x in c), (s,k,c)
        acc[sh:]+=c[:G+1-sh]
    if not acc.any(): continue
    P[s]=acc
tot=np.zeros(G+1,dtype=object)
terms={}
for s,p in P.items():
    t=p.copy(); t[2*(s+1):]-=p[:G+1-2*(s+1)]
    t*=(-1)**s; terms[s]=t; tot+=t
print("G_0 :",list(tot))
for s,p in P.items(): print("P_%d:"%s,list(p))
