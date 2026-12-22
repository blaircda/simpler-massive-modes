"""Separate comparison step for 3N+4<=n<=4N+5: range3_H outputs against the three-term target.  Usage: verify_range3.py target.json H.json ..."""
import json,sys
T={}
for D2,N2,l,v,k3,k2,k1 in json.load(open(sys.argv[1])): T.setdefault((D2,N2),{})[tuple(l)]=(v,k3)
tot=tot3=0
for f in sys.argv[2:]:
    D2,N2,ncl,x=json.load(open(f)); H={tuple(l):v for l,v in x}; t=T[(D2,N2)]
    bad=[(k,t.get(k,(0,0)),H.get(k,0)) for k in set(t)|set(H) if t.get(k,(0,0))[0]!=H.get(k,0)]
    n3=sum(v[1]!=0 for v in t.values()); tot+=sum(v[0]!=0 for v in t.values()); tot3+=n3
    print(f"D={D2/2} N={N2/2} n={(D2+N2)//2+1}: {ncl} classes run, {len(H)} nonzero, k=3 term nonzero in {n3}, mismatches {len(bad)}",bad[:3])
print("nonzero classes",tot,"with k=3 term",tot3)
