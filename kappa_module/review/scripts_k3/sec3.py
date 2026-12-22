import sys,io,contextlib
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
F3=r.term(3,6)
names={(0,0,0,0):'singlet',(2,0,0,0):'8v',(1,1,1,1):'8s',(1,1,1,-1):'8c',(2,2,0,0):'28'}
for d in range(0,4):
    out=[]
    for p,h in sorted(F3[d].items()):
        for l,v in r.irreps(h).items(): out.append((names.get(l,l),'p=%d'%(p+2),v))
    print(f"k=3 term at D-2N={3+d/2}: {out}")
