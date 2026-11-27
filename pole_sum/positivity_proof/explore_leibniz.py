"""Where are the pole terms |t_k| non-increasing in k (Leibniz => E >= t_2 - t_3 >= 0)?  Scan cache, no data."""
import explore_load as L, sk_region, sys
sys.path.insert(0,'../positivity_scan'); import scan
nmax,S=L.load(int(sys.argv[1])); M=sk_region.merged(S)
for n in range(4,nmax+1,3):
    F,_=scan.level(M,n)
    bad={}  # twoN -> count of non-Leibniz classes
    allc={}
    for c,(t,per) in F.items():
        tw=c[0]; allc[tw]=allc.get(tw,0)+1
        ks=sorted(per)
        a=[abs(per[k]) for k in range(2,max(ks)+1)]
        if any(a[i+1]>a[i] for i in range(len(a)-1)):
            bad[tw]=bad.get(tw,0)+1
    mx=max(bad) if bad else 0
    print(n, "max 2N with a non-Leibniz class:",mx, " (n-1)/2N=%.2f"%((n-1)/max(mx,1)*2) if mx else "", "non-Leibniz classes:",sum(bad.values()),"of",len(F))
