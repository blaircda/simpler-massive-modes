"""Separate comparison step: range_H output against range_target output; and low_N_exact against A_target."""
import json,sys
T={}
for D2,N,l,v in json.load(open(sys.argv[1])): T.setdefault(D2,{})[(N,tuple(l))]=v
for f in sys.argv[2:]:
    D2,x=json.load(open(f)); H={(N,tuple(l)):v for N,l,v in x}; t=T.get(D2,{})
    bad=[(k,t.get(k,0),H.get(k,0)) for k in set(t)|set(H) if t.get(k,0)!=H.get(k,0)]
    lv=sorted({(D2+N)//2+1 for N,_ in t})
    print(f"D={D2/2}: levels n={lv[0]}..{lv[-1]}, nonzero classes {len(t)}, largest multiplicity {max(t.values())}, mismatches {len(bad)}",bad[:3])
A={int(n):{(N,tuple(l)):v for N,l,v in x} for n,x in json.load(open('results/A_target_n12.json')).items()}
L={}
for n,N,l,v in json.load(open('results/low_N_exact.json')): L[(n,N,tuple(l))]=v
R={(n,N,l):v for n in A for (N,l),v in A[n].items() if N<=5 and n<=3*N/2+3}
print("N<=5/2, n<=3N+3, exact over Q: classes",len(R),"mismatches",sum(R.get(k,0)!=L.get(k,0) for k in set(R)|set(L)))
