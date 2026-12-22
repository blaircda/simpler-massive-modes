"""Two-term target [k=1]-[k=2] (and [k=3], which must vanish) at D=2N+5/2 (half-integer N), the level n=3N+7/2 that lies
in neither n<=3N+3 nor 3N+4<=n.  Same extraction as range3_target.py, no range filter.  Usage: gap_target.py out.json D2 N2"""
import json,sys,io,contextlib
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
out=sys.argv[1]; D2=int(sys.argv[2]); N2=int(sys.argv[3]); sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
def tot(f):
    o={}
    for h in f.values():
        for l,v in r.irreps(h).items(): o[l]=o.get(l,0)+v
    return o
F={k:r.term(k,D2) for k in (1,2,3)}; res=[]
I={k:(tot(F[k][D2-(k-1)*(N2+2)-2*(k//2)]) if D2-(k-1)*(N2+2)-2*(k//2)>=0 else {}) for k in (1,2,3)}
for l in sorted(set().union(*I.values())):
    if l[0]>N2 or (N2-l[0])%2: continue
    a=[I[k].get(l,0) for k in (1,2,3)]; res.append([D2,N2,list(l),a[0]-a[1]+a[2],a[2],a[1],a[0]])
json.dump(res,open(out,'w')); print("classes",len(res),"k3 nonzero",sum(x[4]!=0 for x in res),"nonzero",sum(x[3]!=0 for x in res))
