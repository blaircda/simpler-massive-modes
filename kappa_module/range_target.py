"""Two-term prediction in the range n<=3N+3: [k=1 term] - [k=2 term] of the pole sum, at fixed depth D=n-1-N. Reads no data.
Usage: range_target.py out.json D2 D2 ...   (D2 = 2D)"""
import json,sys,io,contextlib
out=sys.argv[1]; DD=list(map(int,sys.argv[2:])); sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
def tot(f):
    o={}
    for h in f.values():
        for l,v in r.irreps(h).items(): o[l]=o.get(l,0)+v
    return o
G=max(DD); F1=r.term(1,G); F2=r.term(2,G); res=[]
for D2 in DD:
    I1=tot(F1[D2])
    for N2 in range(0,D2-3):
        if D2>2*N2+4 or (D2+N2)%2: continue
        # k=2: q^(N+1) q^(e_2-1) with e_2-1=1
        d=D2-(N2+2)-2; I2=tot(F2[d]) if d>=0 else {}
        c=[[N2,list(l),I1.get(l,0)-I2.get(l,0)] for l in sorted(set(I1)|set(I2)) if l[0]<=N2 and (N2-l[0])%2==0]   # Spin(10) weights only: N = lam_1 mod 1
        res+=[[D2]+x for x in c if x[2]]
json.dump(res,open(out,'w')); print("target classes",len(res),"negative:",sum(x[3]<0 for x in res))
