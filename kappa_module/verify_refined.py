import json,sys
a={(n,N,tuple(l),p):v for n,N,l,p,v in json.load(open(sys.argv[1]))}; b={(n,N,tuple(l),p):v for n,N,l,p,v in json.load(open(sys.argv[2]))}
ns=sorted({k[0] for k in b})
for n in ns:
    A={k:v for k,v in a.items() if k[0]==n}; B={k:v for k,v in b.items() if k[0]==n}
    bad=[(k[1:],A.get(k,0),B.get(k,0)) for k in set(A)|set(B) if A.get(k,0)!=B.get(k,0)]
    print(f"n={n}: refined entries H {len(B)}, pole formula {len(A)}, mismatches {len(bad)}",sorted(bad)[:4])
