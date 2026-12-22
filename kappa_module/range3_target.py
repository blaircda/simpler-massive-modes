"""Three-term prediction in the range 3N+3<n<=4N+5: [k=1]-[k=2]+[k=3] of the pole sum, at fixed D=n-1-N with 2N+2<D<=3N+4
(for half-integer N the first level D=2N+5/2 has [k=3]=0 and is not covered by PROOF_RANGE.md).
Reads no data.  Usage: range3_target.py out.json D2 D2 ...   (D2 = 2D).  Output rows: D2, N2, lam2, total, k3-term, k2-term, k1-term."""
import json,sys,io,contextlib
out=sys.argv[1]; DD=list(map(int,sys.argv[2:])); sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
def tot(f):
    o={}
    for h in f.values():
        for l,v in r.irreps(h).items(): o[l]=o.get(l,0)+v
    return o
G=max(DD); F={k:r.term(k,G) for k in (1,2,3)}; res=[]
for D2 in DD:
    for N2 in range(0,D2+1):
        if not (2*N2+4<D2<=3*N2+8) or (D2+N2)%2: continue        # 2N+2 < D <= 3N+4, i.e. 3N+3 < n <= 4N+5
        # k-th term starts at D=(k-1)(N+1)+floor(k/2)
        I={k:(tot(F[k][D2-(k-1)*(N2+2)-2*(k//2)]) if D2-(k-1)*(N2+2)-2*(k//2)>=0 else {}) for k in (1,2,3)}
        for l in sorted(set().union(*I.values())):
            if l[0]>N2 or (N2-l[0])%2: continue
            a=[I[k].get(l,0) for k in (1,2,3)]; res.append([D2,N2,list(l),a[0]-a[1]+a[2],a[2],a[1],a[0]])
json.dump(res,open(out,'w'))
print("classes",len(res),"with nonzero k=3 term:",sum(x[4]>0 for x in res),"nonzero total:",sum(x[3]!=0 for x in res),"negative:",sum(x[3]<0 for x in res))
