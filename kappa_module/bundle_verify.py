"""Comparison step: H^0 from bundle_check.py against the refined pole sum.
usage: bundle_verify.py poles.json NMAX check1.json ...      (parts of one E are merged)
Second line per E: every (Lambda,nu>0) with n<=NMAX, where H^0=c_0 outside the cells of the check files (no other c_i there)."""
import sys,json
from collections import defaultdict
from bundle_cells import fock,irr
A=defaultdict(dict); NM=int(sys.argv[2])
for n,N,l,p,v in json.load(open(sys.argv[1])):
    if l[0]<=N and v:
        e=2*(n-1)-(N+2*p); k=((N,)+tuple(l),N+2*p); A[e][k]=A[e].get(k,0)+v
G=defaultdict(dict); skipped=defaultdict(int)
for fn in sys.argv[3:]:
    d=json.load(open(fn)); g=(d["E2"],d["c"]); skipped[g]+=len(d["skipped"])
    for L,nu2,H,c in d["cells"]: G[g][(tuple(L),nu2)]=H
for (E2,c),cell in sorted(G.items(),key=lambda t:(-t[0][1],t[0][0])):
    a=A.get(E2,{}); n=bad=0
    for (L,nu2),H in cell.items():
        if nu2>0 and (E2+nu2)//2+1<=NM: n+=1; bad+=H[0]!=a.get((L,nu2),0)
    P={}
    for (p,b),f in fock(E2)[E2].items():
        for lam,m in irr(f).items():
            for N2 in range(lam[0],2*(NM-1)-E2-2*p+1):
                if (N2-lam[0])%2==0 and N2+2*p>0: k=((N2,)+lam,N2+2*p); P[k]=P.get(k,0)+m
    for k,H in cell.items():
        if k[1]>0 and (E2+k[1])//2+1<=NM: P[k]=H[0]
    P={k:v for k,v in P.items() if v}; B={k:v for k,v in a.items() if k[1]>0}
    diff=sum(P.get(k,0)!=B.get(k,0) for k in set(P)|set(B))
    print(f"E={E2/2} c={c}: cells {n}, skipped {skipped[(E2,c)]}, mismatches {bad}; all (Lambda,nu>0), n<={NM}: {len(set(P)|set(B))} non-zero classes, mismatches {diff}")
