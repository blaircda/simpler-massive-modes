"""Formula-only consistency scan for K3.md §2: if Conjecture K_nu holds and the deficit identity holds, then for N>=3
delta_nu = [k=3]_nu - [k=4]_nu + ... >= 0 in every (n,N,lam,nu).  Also: mult_nu >= [k=1]_nu-[k=2]_nu is then the same statement.
Reports any violation, and the classes beyond the range n<=3N+3 where [k=1]-[k=2] > 0 (nontrivial instances of the bound)."""
import sys,io,contextlib,json
sys.path.insert(0,'/home/chris/Programming/Projects/simpler-massive-modes/kappa_module')
sys.argv=['x','2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()):
    import refined_poles as r
G=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1]!='2' else 34
G=34
KM=4
F={k:r.term(k,G) for k in range(1,KM+1)}
irr={}
for k in range(1,KM+1):
    for d,f in enumerate(F[k]):
        for p,h in f.items():
            for l,v in r.irreps(h).items(): irr[(k,d,p,l)]=v
viol=[];nontriv=[];cnt=0
for N2 in range(6,G+1):
    for D2 in range(2*N2+5,G+1):
        if (D2+N2)%2: continue
        if D2<=2*N2+4: continue
        lams=set(l for (k,d,p,l) in irr if l[0]<=N2 and (N2-l[0])%2==0)
        for l in lams:
            for P in range(0,30):
                parts=[]
                for k in range(1,KM+1):
                    d=D2-(k-1)*(N2+2)-2*(k//2)
                    parts.append(irr.get((k,d,P-(k-1),l),0) if d>=0 else 0)
                if not any(parts): continue
                cnt+=1
                # k=5 starts at D=4N+6: ensure not reached
                assert D2<4*(N2+2)+4
                delta=parts[2]-parts[3]
                if delta<0: viol.append((D2,N2,l,P,parts))
                if parts[0]-parts[1]>0: nontriv.append((D2,N2,l,P,parts))
print(f"G={G}: entries with N>=3 beyond n<=3N+3: {cnt}; delta_nu<0 violations: {len(viol)}; entries with [k=1]-[k=2]>0: {len(nontriv)}")
for v in viol[:10]: print("  VIOLATION",v)
for v in sorted(nontriv)[:15]: print("  nontrivial",v)
json.dump({'viol':viol,'nontriv':nontriv},open('scan_delta.json','w'))
