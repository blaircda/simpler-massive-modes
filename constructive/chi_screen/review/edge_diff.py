# Reviewer probe (chi_screen mini-review). Run from repo root: python3 constructive/chi_screen/review/edge_diff.py CHI_DIR V5
# Verification-side only (reads the stored uplift so10_uplift/data/R10.json); never imported by a builder.
import json,sys
S=sys.argv[1]
R10=json.load(open('so10_uplift/data/R10.json'))['levels']
cls=lambda w:tuple(w[:4])+(abs(w[4]),)
for v in sys.argv[2:]:
  c=json.load(open(f'{S}/{v}_D11.json'))['so10']
  for n in range(6,13):
    A,C={},{}
    for e in R10[str(n)]['canonical_R10_D5']: A[cls(e['ambient2'])]=A.get(cls(e['ambient2']),0)+e['mult']
    for w,m in c.get(str(n-1),[]): C[cls(w)]=C.get(cls(w),0)+m
    df={k:C.get(k,0)-A.get(k,0) for k in set(A)|set(C) if C.get(k,0)!=A.get(k,0)}
    edge=all(k[0]==k[1] for k in df)
    neg={k:m for k,m in C.items() if m<0}
    print(v,n,'ndiff',len(df),'all-edge' if edge else 'NOT-edge', sorted(df.items())[:8], 'chi<0:',neg)
