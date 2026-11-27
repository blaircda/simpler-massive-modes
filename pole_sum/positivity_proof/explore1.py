import explore_load as L, sk_region, json
nmax,S=L.load(70); M=sk_region.merged(S)
sp=(1,1,1,1)
Esp=[sum((-1)**k*M[k].get(2*n-k,{}).get(sp,0) for k in M) for n in range(0,nmax+1)]
Esg=[(1 if n>=1 else 0)+sum((-1)**k*M[k].get(2*n,{}).get((0,0,0,0),0) for k in M) for n in range(0,nmax+1)]
json.dump({"spinor":Esp,"singlet":Esg},open("results/tight_series_n70.json","w"))
print("spinor",Esp[:40]); print("singlet",Esg[:40])
